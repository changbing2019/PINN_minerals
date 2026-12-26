# ============================================================
# Equilibrium PINN — OPTION 1 (De Simoni consistent)
# Solve ONLY conservative component u
# Species obtained analytically (global equilibrium)
# ============================================================

import torch
import torch.nn as nn
import numpy as np
import matplotlib.pyplot as plt
import os
import pandas as pd
import argparse


device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
# Explicitly initialize CUDA context to avoid cuBLAS warning
if torch.cuda.is_available():
    torch.cuda.current_device()

torch.manual_seed(42)
np.random.seed(42)

# ------------------------------------------------------------
# 1. Physical parameters
# ------------------------------------------------------------

x_max = 10.0
t_max = 300.0   # d; matches the CORE2D run (was 150 until 2026-12-14; old model kept as model/pinn_model_t150.pt)

V = 0.1
D = 0.1

Keq_AB = 0.1
Keq_CB = 0.01
Ktot = Keq_AB + Keq_CB  # ✅ valid here (both minerals present)

# Initial / boundary
A_ic, B_ic, C_ic = 0.2, 0.5, 0.02
A_bc, B_bc, C_bc = 0.3, 0.1, 1.0

u_ic = A_ic - B_ic + C_ic
u_bc = A_bc - B_bc + C_bc

# ------------------------------------------------------------
# 2. Neural network (ONLY u)
# ------------------------------------------------------------

class PINN(nn.Module):
    def __init__(self, width=64):
        super().__init__()

        self.net = nn.Sequential(
            nn.Linear(2, width),
            nn.Tanh(),
            nn.Linear(width, width),
            nn.Tanh(),
            nn.Linear(width, width),
            nn.Tanh(),
            nn.Linear(width, 1)
        )

    def forward(self, x, t):
        xt = torch.cat([x, t], dim=1)
        u = self.net(xt)

        return u

# ------------------------------------------------------------
# 3. Autograd helper
# ------------------------------------------------------------

def grad(y, x):
    return torch.autograd.grad(
        y, x,
        grad_outputs=torch.ones_like(y),
        create_graph=True
    )[0]

# ------------------------------------------------------------
# 4. ADR operator
# ------------------------------------------------------------

def ADR(C, x, t):
    dCdt = grad(C, t) / t_max
    dCdx = grad(C, x) / x_max
    d2Cdx = grad(dCdx, x) / x_max
    return dCdt + V * dCdx - D * d2Cdx

# ------------------------------------------------------------
# 5. Analytical speciation (GLOBAL EQUILIBRIUM ✅)
# ------------------------------------------------------------

def speciation(u):

    sqrt_term = torch.sqrt(u**2 + 4*Ktot)

    B = (-u + sqrt_term) / 2.0
    A = Keq_AB / B
    C = Keq_CB / B

    return A, B, C

# ------------------------------------------------------------
# 6. Reaction rate (De Simoni)
# ------------------------------------------------------------

def reaction_rate(u, x):

    du_dx = grad(u, x) / x_max
    mixing = D * du_dx**2

    d2B_du2 = 2*Ktot / (u**2 + 4*Ktot)**1.5

    r = d2B_du2 * mixing

    return r

# ------------------------------------------------------------
# 7. Residuals (ONLY u equation ✅)
# ------------------------------------------------------------

def compute_residuals(model, x, t):

    u = model(x, t)

    R_u = ADR(u, x, t)

    return R_u

# ------------------------------------------------------------
# 8. Loss function (clean + stable)
# ------------------------------------------------------------

def loss_fn(model, x_col, t_col, x_bc, t_bc, x_ic, t_ic):

    u = model(x_col, t_col)
    # NONDIMENSIONAL RESIDUAL (2026-12-14): ADR() returns mol/L/day; multiplied by
    # t_max it is in mol/L, like the IC/BC errors.  Raw, a residual as large as the
    # equation's own terms scored ~1e-6 and the optimiser could ignore the PDE (found
    # in the kinetic scripts).  The PDE weight is therefore 1 (was 10x on the raw residual).
    loss_pde = torch.mean((t_max * ADR(u, x_col, t_col))**2)

    # IC
    u_ic_pred = model(x_ic, t_ic)
    loss_ic = torch.mean((u_ic_pred - u_ic)**2)

    # BC
    u_bc_pred = model(x_bc, t_bc)
    loss_bc = torch.mean((u_bc_pred - u_bc)**2)

    return loss_pde + loss_ic + loss_bc

# ------------------------------------------------------------
# 9. Sampling
# ------------------------------------------------------------

def sample_points(N):
    x = torch.rand(N,1, device=device, requires_grad=True)
    t = torch.rand(N,1, device=device, requires_grad=True)
    return x, t

# ------------------------------------------------------------
# 10. Training
# ------------------------------------------------------------

def train(n_epochs=20000, lr=1e-4, cosine=False):

    model = PINN().to(device)
    optimizer = torch.optim.Adam(model.parameters(), lr=lr)
    # optional cosine decay to 1 % of lr, as in the kinetic scripts (added 2026-12-14)
    sched = (torch.optim.lr_scheduler.CosineAnnealingLR(optimizer, T_max=n_epochs, eta_min=lr * 0.01)
             if cosine else None)

    for epoch in range(n_epochs):

        x_col, t_col = sample_points(3000)

        x_bc = torch.zeros(500,1, device=device, requires_grad=True)
        t_bc = torch.rand(500,1, device=device, requires_grad=True)

        x_ic = torch.rand(500,1, device=device, requires_grad=True)
        t_ic = torch.zeros(500,1, device=device, requires_grad=True)

        loss = loss_fn(model, x_col, t_col, x_bc, t_bc, x_ic, t_ic)

        optimizer.zero_grad()
        loss.backward()
        optimizer.step()
        if sched is not None:
            sched.step()

        if epoch % 1000 == 0 or epoch == n_epochs - 1:
            print(f"Epoch {epoch}, Loss = {loss.item():.3e}")

    return model

# ------------------------------------------------------------
# 11. Prediction (fixed + consistent)
# ------------------------------------------------------------

@torch.no_grad()
def predict_spatial(model, t_snapshot, n_x=200):

    x = np.linspace(0, x_max, n_x)
    t = np.full_like(x, t_snapshot)

    x_t = torch.tensor(x.reshape(-1,1)/x_max, dtype=torch.float32, device=device)
    t_t = torch.tensor(t.reshape(-1,1)/t_max, dtype=torch.float32, device=device)

    u_pred = model(x_t, t_t)

    A, B, C = speciation(u_pred)

    return x, A.cpu().numpy(), B.cpu().numpy(), C.cpu().numpy()

# ------------------------------------------------------------
# 12. Plotting
# ------------------------------------------------------------

def plot_spatial(model):

    times = [50, 100, 200, 300]

    plt.figure(figsize=(12,8))

    for t_snap in times:
        x, A, B, C = predict_spatial(model, t_snap)

        plt.plot(x, A, label=f"A t={t_snap}")
        plt.plot(x, B, '--', label=f"B t={t_snap}")
        plt.plot(x, C, ':', label=f"C t={t_snap}")

    plt.xlabel("Distance")
    plt.ylabel("Concentration")
    plt.title("Spatial Profiles (Option 1)")
    plt.legend()
    plt.grid()
    plt.tight_layout()
    plt.savefig(os.path.join("figures", "spatial_profiles.png"),dpi=600)
    #plt.show()

def try_to_numeric(s):
    try:
        return pd.to_numeric(s)
    except Exception:
        return s


def read_outputSPX(file_path):
    """
    Read and process an SPX output file, extracting time-stepped node data into a DataFrame.
    Parameters:
        file_path (str): Path to the SPX output file.
    Returns:
        pd.DataFrame: DataFrame containing node data for all time steps.
    """
    with open(file_path, "r",encoding="latin-1") as f:
        lines = f.readlines()

    times = []
    for line in lines:
        if "Time ==> " in line:
            time_value = float(line.split()[-1])
            times.append(time_value)

    section_indices = []
    for i, line in enumerate(lines):
        if "node" in line.lower():
            section_indices.append(i)
    section_indices.append(len(lines))

    df_spx = pd.DataFrame()
    l = 0
    for i, j in zip(section_indices[:-1], section_indices[1:]):
        if j != len(lines):
            j -= 3
        seclines = lines[i:j]
        column_line = seclines[0].replace("\t", "").replace("#", "").strip()
        columns = column_line.split()
        data = [
            line.split()
            for line in seclines[2:]
            if line.strip() and not any(x in line for x in ("--", "#"))
        ]
        df_temp = pd.DataFrame(data, columns=columns)
        df_temp["Time"] = times[l]
        l += 1
        df_temp = df_temp.applymap(try_to_numeric)
        df_spx = pd.concat([df_spx, df_temp], ignore_index=True)
    return df_spx

def read_outputSPT(file_path):
    """
    Read and process an SPT output file into a DataFrame, skipping header rows.
    Parameters:
        file_path (str): Path to the SPT output file.
    Returns:
        pd.DataFrame: DataFrame containing SPT data.
    """
    skiprows = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 11]
    df = pd.read_csv(file_path, skiprows=skiprows, sep=r"\s+",encoding="latin-1")
    cols = [col.strip() for col in df.columns]
    cols = cols[1:]
    df = df.iloc[:, :-1]
    df.columns = cols
    return df


def plot_spatial_profiles(model, spx_df):

    times = [50, 100, 200, 300]

    # visual encoding
    colors = ['tab:blue', 'tab:orange', 'tab:green', 'tab:red']
    linestyles = ['-', '--', '-.', ':']
    markers = ['o', 's', '^', 'd']   # for CORE2D

    fig, ax = plt.subplots(3, 1, figsize=(10, 10), sharex=True)

    for i, t_snap in enumerate(times):

        # PINN prediction
        x, A, B, C = predict_spatial(model, t_snap)

        # CORE2D data
        core = spx_df[spx_df['Time'] == t_snap]

        # ----------------------
        # A
        # ----------------------
        ax[0].scatter(core['Distance(dm)'], core['A+'],
                      marker=markers[i],
                      edgecolors=colors[i],
                      facecolors='none',
                      s=40,
                      label=fr'CORE2D ($t={t_snap}$)' if i == 0 else None)

        ax[0].plot(x, A,
                   color=colors[i],
                   linestyle=linestyles[i],
                   linewidth=2,
                   label=fr'PINN ($t={t_snap}$)')

        # ----------------------
        # B
        # ----------------------
        ax[1].scatter(core['Distance(dm)'], core['B-'],
                      marker=markers[i],
                      edgecolors=colors[i],
                      facecolors='none',
                      s=40,
                      label=fr'CORE2D ($t={t_snap}$)' if i == 0 else None)

        ax[1].plot(x, B,
                   color=colors[i],
                   linestyle=linestyles[i],
                   linewidth=2)

        # ----------------------
        # C
        # ----------------------
        ax[2].scatter(core['Distance(dm)'], core['C+'],
                      marker=markers[i],
                      edgecolors=colors[i],
                      facecolors='none',
                      s=40,
                      label=fr'CORE2D ($t={t_snap}$)' if i == 0 else None)

        ax[2].plot(x, C,
                   color=colors[i],
                   linestyle=linestyles[i],
                   linewidth=2)

    # ----------------------
    # Formatting
    # ----------------------
    titles = ['A', 'B', 'C']

    for i in range(3):
        ax[i].set_ylabel('Concentration')
        ax[i].set_title(f'Spatial Profiles ({titles[i]})')
        ax[i].grid(True)

        # cleaner legend
        ax[i].legend(frameon=True, fontsize=9)

    ax[2].set_xlabel('Distance')

    fig.tight_layout()

    os.makedirs("figures", exist_ok=True)
    fig.savefig("figures/spatial_profiles.png", dpi=600)


# ------------------------------------------------------------
# 10. Prediction helper (FIXED)
# ------------------------------------------------------------

@torch.no_grad()
def predict_breakthrough(model, x_location, n_t=300):

    t = np.linspace(0, t_max, n_t)

    x_np = np.full_like(t, x_location)

    x_t = torch.tensor(x_np.reshape(-1,1)/x_max,
                       dtype=torch.float32, device=device)
    t_t = torch.tensor(t.reshape(-1,1)/t_max,
                       dtype=torch.float32, device=device)

    u = model(x_t, t_t)
    A, B, C = speciation(u)

    return t, A.cpu().numpy(), B.cpu().numpy(), C.cpu().numpy()



def plot_breakthrough(model, spt_df):

    locations = [2.0, 4.0, 7.0]

    # visual encoding
    colors = ['tab:blue', 'tab:orange', 'tab:green']
    linestyles = ['-', '--', '-.']
    markers = ['o', 's', '^']   # for CORE2D

    fig, ax = plt.subplots(3, 1, figsize=(10, 8), sharex=True)

    for i, xloc in enumerate(locations):

        # PINN prediction
        t, A, B, C = predict_breakthrough(model, xloc)

        # CORE2D data
        core = spt_df[spt_df['X(dm)'] == xloc]

        # ----------------------
        # A
        # ----------------------
        ax[0].scatter(core['Time'], core['A+'],
                      marker=markers[i],
                      edgecolors=colors[i],
                      facecolors='none',
                      s=40,
                      label=fr'CORE2D ($x={xloc}$)' if i == 0 else None)

        ax[0].plot(t, A,
                   color=colors[i],
                   linestyle=linestyles[i],
                   linewidth=2,
                   label=fr'PINN ($x={xloc}$)')

        # ----------------------
        # B
        # ----------------------
        ax[1].scatter(core['Time'], core['B-'],
                      marker=markers[i],
                      edgecolors=colors[i],
                      facecolors='none',
                      s=40,
                      label=fr'CORE2D ($x={xloc}$)' if i == 0 else None)

        ax[1].plot(t, B,
                   color=colors[i],
                   linestyle=linestyles[i],
                   linewidth=2)

        # ----------------------
        # C
        # ----------------------
        ax[2].scatter(core['Time'], core['C+'],
                      marker=markers[i],
                      edgecolors=colors[i],
                      facecolors='none',
                      s=40,
                      label=fr'CORE2D ($x={xloc}$)' if i == 0 else None)

        ax[2].plot(t, C,
                   color=colors[i],
                   linestyle=linestyles[i],
                   linewidth=2)

    # ----------------------
    # Formatting
    # ----------------------
    titles = ['A', 'B', 'C']

    for i in range(3):
        ax[i].set_ylabel('Concentration')
        ax[i].set_title(f'Breakthrough Curves ({titles[i]})')
        ax[i].grid(True)

        ax[i].legend(frameon=True, fontsize=9)

    ax[2].set_xlabel('Time')

    fig.tight_layout()

    os.makedirs("figures", exist_ok=True)
    fig.savefig("figures/breakthrough_curves.png", dpi=600)


def global_reaction_rate(model, nx=300, nt=200):

    x = np.linspace(0, x_max, nx)
    t = np.linspace(0, t_max, nt)

    R_global = []

    for t_val in t:

        x_t = torch.tensor(x.reshape(-1,1)/x_max,
                           dtype=torch.float32,
                           device=device,
                           requires_grad=True)

        t_t = torch.full_like(x_t, t_val/t_max, requires_grad=True)


        u = model(x_t, t_t)
        r = reaction_rate(u, x_t)
        # Detach after all autograd operations
        r_np = r.detach().cpu().numpy().flatten()
        # integrate over space
        integral = np.trapz(r_np, x)
        R_global.append(integral)

    return t, np.array(R_global)

def plot_global_reaction(model):

    t, R = global_reaction_rate(model)

    plt.figure(figsize=(8,5))
    plt.plot(t, R)

    plt.xlabel("Time")
    plt.ylabel("Global reaction rate")
    plt.title("Global Reaction Rate (Domain Integral)")
    plt.grid()
    plt.tight_layout()
    #plt.show()
    os.makedirs("figures", exist_ok=True)
    plt.savefig(os.path.join("figures", "global_reaction_rate.png"),dpi=600)


def compute_mineral_profile(model, t_snapshot, nx=200, nt=200):

    # spatial grid
    x = np.linspace(0, x_max, nx)

    # time grid for integration
    t_vals = np.linspace(0, t_snapshot, nt)

    P = np.zeros(nx)

    for i, t_val in enumerate(t_vals):
        x_t = torch.tensor(x.reshape(-1,1)/x_max,
                           dtype=torch.float32, device=device,
                           requires_grad=True)
        t_t = torch.full_like(x_t, t_val/t_max, requires_grad=True)

        u = model(x_t, t_t)
        r = reaction_rate(u, x_t)

        # integrate using trapezoidal rule
        if i == 0 or i == len(t_vals)-1:
            P += r.detach().cpu().numpy().flatten()
        else:
            P += 2*r.detach().cpu().numpy().flatten()

    dt = t_snapshot / (nt-1)
    P = P * dt / 2.0

    return x, P


def plot_minerals(model):

    times = [50, 100, 200, 300]

    plt.figure(figsize=(10,6))

    for t_snap in times:
        x, P = compute_mineral_profile(model, t_snap)
        plt.plot(x, P, label=f'Mineral @ t={t_snap}')

    plt.xlabel("Distance")
    plt.ylabel("Mineral amount")
    plt.title("Mineral Mass Evolution")
    plt.legend()
    plt.grid()
    plt.tight_layout()
    os.makedirs("figures", exist_ok=True)
    plt.savefig(os.path.join("figures", "mineral_mass_evolution.png"),dpi=600)
    #plt.show()


# ------------------------------------------------------------
# 13. Run
# ------------------------------------------------------------

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Case 3 equilibrium PINN")
    parser.add_argument("--train", action="store_true", help="Train model before plotting")
    parser.add_argument("--epochs", type=int, default=20000)
    parser.add_argument("--lr", type=float, default=1e-4)
    parser.add_argument("--cosine", action="store_true", help="cosine-anneal the learning rate to 1 %%")
    args = parser.parse_args()

    do_train = args.train
    script_dir = os.path.dirname(os.path.abspath(__file__))
    os.chdir(script_dir)

    if do_train:
        model = train(n_epochs=args.epochs, lr=args.lr, cosine=args.cosine)
        os.makedirs(os.path.join(script_dir, "model"), exist_ok=True)
        torch.save(model.state_dict(), os.path.join(script_dir, "model", "pinn_model.pt"))
        print("Model saved to model/pinn_model.pt")
    else:
        model = PINN()

        # To get the folder of the current .py file:
        model_path = os.path.join(script_dir, "model", "pinn_model.pt")
        model.load_state_dict(torch.load(model_path, map_location=device))
        model.to(device)
        model.eval()

    #plot_spatial(model)
    core2d_dir = os.path.join(script_dir, "core2dv4_mineralEq_run3")
    spx_path = os.path.join(core2d_dir, "outspx.out")
    spt_path = os.path.join(core2d_dir, "outspt.out")

    df_spx = read_outputSPX(spx_path)
    df_spt = read_outputSPT(spt_path)

    plot_breakthrough(model,df_spt)
    plot_spatial_profiles(model,df_spx)

    plot_minerals(model)
    plot_global_reaction(model)
    
