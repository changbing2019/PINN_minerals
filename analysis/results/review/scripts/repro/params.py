import sys, torch
from pathlib import Path
ROOT = Path(__file__).resolve().parents[5]  # repository root
K1D, K2D = ROOT/"mineralreaction_kin", ROOT/"2Dcases/kin"
CK = {
 "E1-1D": ROOT/"mineralreactions_equ/Case1/model/pinn_model.pt",
 "E2-1D": ROOT/"mineralreactions_equ/Case2/model/pinn_model.pt",
 "E3-1D": ROOT/"mineralreactions_equ/Case3/model/pinn_model.pt",
 "K1-1D-Da0.1": K1D / "models_K1_k1e-3_causal_then_plain_120k/model_final.pt",
 "K1-1D-Da1":   K1D / "models_K1_k1e-2_causal_then_plain_120k/model_final.pt",
 "K1-1D-Da10":  K1D / "models_K1_k1e-1_w128f16_causal_then_plain_120k/model_final.pt",
 "K2-1D":       K1D / "models_K2_k1e-3_causal_then_plain_120k/model_final.pt",
 "K3-1D":       K1D / "models_K3_k1e-3_causal_then_plain_120k/model_final.pt",
 "K1-2D-Da0.1": K2D / "Case1/models_K1_k1e-3_ebtie_causal_then_plain_120k/phase2_model.pth",
 "K1-2D-Da1":   K2D / "Case1/models_K1_k1e-2_ebtie_causal_then_plain_120k/phase2_model.pth",
 "K1-2D-Da10":  K2D / "Case1/models_K1_k1e-1_ebtie_causal_then_plain_120k/phase2_model.pth",
 "K2-2D":       K2D / "Case2/models_K2_k1e-3_ebtie_causal_then_plain_120k/phase2_model.pth",
 "K3-2D":       K2D / "Case3/models_K3_k1e-3_ebtie_causal_then_plain_120k/phase2_model.pth",
 "E1-2D":       ROOT/"2Dcases/Equ/case1/model/pinn_desimoni_v4_final.pth",
}
for n, p in CK.items():
    sd = torch.load(p, map_location="cpu", weights_only=False)
    if isinstance(sd, dict) and "model_state_dict" in sd: sd = sd["model_state_dict"]
    print(f"== {n}  {p.name} exists={p.exists()} mtime")
    for k, v in sd.items():
        if torch.is_tensor(v): print(f"   {k:40s} {tuple(v.shape)} {v.dtype} rg?")
