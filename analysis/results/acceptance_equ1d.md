# PINN acceptance against CORE2D: 1-D equilibrium cases (0-300 d)

Criteria (fixed in `analysis/acceptance.py`):

- `node_nrmse`: {'solute': 0.05, 'mineral': 0.1}
- `node_nse`: {'solute': 0.95, 'mineral': 0.9}
- `field_nrmse`: {'solute': 0.05, 'mineral': 0.1}
- `integral_rel_err`: 0.1
- `t50_rel_err`: 0.1
- `sign_agreement`: 1.0
- thresholds relaxed to 3× the CORE2D discretization error where that is larger
- mineral field NRMSE, ∫ΔM and sign agreement are scored without CORE2D's inflow nodes (x = min x, never reacted by CORE2D); all-node values are listed as info rows
- field NRMSE, the kinetic-signal ratio and the discretization estimate use the snapshots with t > 0 (CORE2D's t = 0 snapshot already holds inflow water on the inflow nodes); values with t = 0 are listed as info rows
- PINN field RMSE ≤ 1/3 of the kinetic-vs-equilibrium signal

## Summary

| case | checks | failed | verdict |
|---|---|---|---|
| E1-1D | 26 | 8 | **FAIL** |
| E2-1D | 26 | 3 | **FAIL** |
| E3-1D | 30 | 4 | **FAIL** |

## E1-1D

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| node NRMSE | A+ | node 21 (x=2) | 0.0133 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 21 (x=2) | 0.952 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 21 (x=2) | 0.35 | <= 0.1 | ❌ | t50 CORE2D 13.2 d, PINN 17.9 d |
| node NRMSE | A+ | node 42 (x=4) | 0.00935 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 42 (x=4) | 0.989 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 42 (x=4) | 0.122 | <= 0.1 | ❌ | t50 CORE2D 31.6 d, PINN 35.5 d |
| node NRMSE | A+ | node 71 (x=7) | 0.00748 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 71 (x=7) | 0.996 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 71 (x=7) | 0.0606 | <= 0.1 | ✅ | t50 CORE2D 60.5 d, PINN 64.1 d |
| node NRMSE | B- | node 21 (x=2) | 0.00903 | <= 0.05 | ✅ |  |
| node NSE | B- | node 21 (x=2) | 0.958 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 21 (x=2) | 0.316 | <= 0.1 | ❌ | t50 CORE2D 14.4 d, PINN 18.9 d |
| node NRMSE | B- | node 42 (x=4) | 0.00632 | <= 0.05 | ✅ |  |
| node NSE | B- | node 42 (x=4) | 0.99 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 42 (x=4) | 0.112 | <= 0.1 | ❌ | t50 CORE2D 33.6 d, PINN 37.4 d |
| node NRMSE | B- | node 71 (x=7) | 0.00513 | <= 0.05 | ✅ |  |
| node NSE | B- | node 71 (x=7) | 0.996 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 71 (x=7) | 0.0579 | <= 0.1 | ✅ | t50 CORE2D 63.4 d, PINN 67.0 d |
| node NRMSE | AB | node 21 (x=2) | 1.05e-06 | <= 0.1 | ✅ |  |
| node NRMSE | AB | node 42 (x=4) | 3.36e-07 | <= 0.1 | ✅ |  |
| node NRMSE | AB | node 71 (x=7) | 3.35e-07 | <= 0.1 | ✅ |  |
| field NRMSE | A+ | snapshots t > 0 | 0.0931 | <= 0.05 | ❌ |  |
| field NRMSE (with t = 0, info) | A+ | all snapshots | 0.0924 |  | info |  |
| field NRMSE | B- | snapshots t > 0 | 0.14 | <= 0.05 | ❌ |  |
| field NRMSE (with t = 0, info) | B- | all snapshots | 0.139 |  | info |  |
| field NRMSE | AB | snapshots t > 0, without the 1 inflow node | 0.0854 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | AB | snapshots t > 0 | 0.0845 |  | info |  |
| field NRMSE (with t = 0, info) | AB | all snapshots, without inflow nodes | 0.0847 |  | info |  |
| ∫ΔM relative error | AB | t = 300 d, x ≥ x_1 (without inflow nodes) | 1 | <= 0.1 | ❌ | ∫ΔM CORE2D -10.93, PINN 0.00813 |
| ∫ΔM relative error (all nodes, info) | AB | t = 300 d | 1 |  | info | ∫ΔM CORE2D -18.69, PINN 0.008616 |
| ΔM sign agreement | AB | 98 significant points | 0 | >= 1 | ❌ |  |

## E2-1D

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| node NRMSE | A+ | node 21 (x=2) | 0.00542 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 21 (x=2) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 21 (x=2) | 0.0415 | <= 0.1 | ✅ | t50 CORE2D 21.6 d, PINN 22.5 d |
| node NRMSE | A+ | node 42 (x=4) | 0.00379 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 42 (x=4) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 42 (x=4) | 0.0158 | <= 0.1 | ✅ | t50 CORE2D 45.5 d, PINN 46.2 d |
| node NRMSE | A+ | node 71 (x=7) | 0.00579 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 71 (x=7) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 71 (x=7) | 0.01 | <= 0.1 | ✅ | t50 CORE2D 79.9 d, PINN 80.7 d |
| node NRMSE | B-2 | node 21 (x=2) | 0.00663 | <= 0.05 | ✅ |  |
| node NSE | B-2 | node 21 (x=2) | 0.998 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 21 (x=2) | 0.0558 | <= 0.1 | ✅ | t50 CORE2D 12.9 d, PINN 13.6 d |
| node NRMSE | B-2 | node 42 (x=4) | 0.00436 | <= 0.05 | ✅ |  |
| node NSE | B-2 | node 42 (x=4) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 42 (x=4) | 0.0196 | <= 0.1 | ✅ | t50 CORE2D 31.0 d, PINN 31.6 d |
| node NRMSE | B-2 | node 71 (x=7) | 0.00426 | <= 0.05 | ✅ |  |
| node NSE | B-2 | node 71 (x=7) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 71 (x=7) | 0.0122 | <= 0.1 | ✅ | t50 CORE2D 59.6 d, PINN 60.3 d |
| node NRMSE | A2B | node 21 (x=2) | 4.3e-06 | <= 0.1 | ✅ |  |
| node NRMSE | A2B | node 42 (x=4) | 2.25e-06 | <= 0.1 | ✅ |  |
| node NRMSE | A2B | node 71 (x=7) | 1.39e-05 | <= 0.1 | ✅ |  |
| field NRMSE | A+ | snapshots t > 0 | 0.141 | <= 0.05 | ❌ |  |
| field NRMSE (with t = 0, info) | A+ | all snapshots | 0.14 |  | info |  |
| field NRMSE | B-2 | snapshots t > 0 | 0.019 | <= 0.05 | ✅ |  |
| field NRMSE (with t = 0, info) | B-2 | all snapshots | 0.0193 |  | info |  |
| field NRMSE | A2B | snapshots t > 0, without the 1 inflow node | 0.0854 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | A2B | snapshots t > 0 | 0.0846 |  | info |  |
| field NRMSE (with t = 0, info) | A2B | all snapshots, without inflow nodes | 0.0847 |  | info |  |
| ∫ΔM relative error | A2B | t = 300 d, x ≥ x_1 (without inflow nodes) | 1.03 | <= 0.1 | ❌ | ∫ΔM CORE2D -3.496, PINN 0.1112 |
| ∫ΔM relative error (all nodes, info) | A2B | t = 300 d | 1.02 |  | info | ∫ΔM CORE2D -6.044, PINN 0.1289 |
| ΔM sign agreement | A2B | 98 significant points | 0 | >= 1 | ❌ |  |

## E3-1D

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| node NRMSE | A+ | node 21 (x=2) | 0.00511 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 21 (x=2) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 21 (x=2) | 0.0351 | <= 0.1 | ✅ | t50 CORE2D 17.0 d, PINN 17.6 d |
| node NRMSE | A+ | node 42 (x=4) | 0.00361 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 42 (x=4) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 42 (x=4) | 0.0125 | <= 0.1 | ✅ | t50 CORE2D 38.2 d, PINN 38.6 d |
| node NRMSE | A+ | node 71 (x=7) | 0.00449 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 71 (x=7) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 71 (x=7) | 0.00888 | <= 0.1 | ✅ | t50 CORE2D 69.8 d, PINN 70.5 d |
| node NRMSE | B- | node 21 (x=2) | 0.01 | <= 0.05 | ✅ |  |
| node NSE | B- | node 21 (x=2) | 0.995 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 21 (x=2) | 0.11 | <= 0.1 | ❌ | t50 CORE2D 7.5 d, PINN 8.3 d |
| node NRMSE | B- | node 42 (x=4) | 0.0061 | <= 0.05 | ✅ |  |
| node NSE | B- | node 42 (x=4) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 42 (x=4) | 0.0246 | <= 0.1 | ✅ | t50 CORE2D 20.5 d, PINN 21.0 d |
| node NRMSE | B- | node 71 (x=7) | 0.00494 | <= 0.05 | ✅ |  |
| node NSE | B- | node 71 (x=7) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 71 (x=7) | 0.0146 | <= 0.1 | ✅ | t50 CORE2D 43.2 d, PINN 43.8 d |
| node NRMSE | C+ | node 21 (x=2) | 0.000505 | <= 0.05 | ✅ |  |
| node NRMSE | C+ | node 42 (x=4) | 0.000356 | <= 0.05 | ✅ |  |
| node NRMSE | C+ | node 71 (x=7) | 0.000444 | <= 0.05 | ✅ |  |
| node NRMSE | AB+CB | node 21 (x=2) | 0.000206 | <= 0.1 | ✅ |  |
| node NRMSE | AB+CB | node 42 (x=4) | 0.000127 | <= 0.1 | ✅ |  |
| node NRMSE | AB+CB | node 71 (x=7) | 0.000159 | <= 0.1 | ✅ |  |
| field NRMSE | A+ | snapshots t > 0 | 0.126 | <= 0.05 | ❌ |  |
| field NRMSE (with t = 0, info) | A+ | all snapshots | 0.125 |  | info |  |
| field NRMSE | B- | snapshots t > 0 | 0.0121 | <= 0.05 | ✅ |  |
| field NRMSE (with t = 0, info) | B- | all snapshots | 0.0152 |  | info |  |
| field NRMSE | C+ | snapshots t > 0 | 0.126 | <= 0.05 | ❌ |  |
| field NRMSE (with t = 0, info) | C+ | all snapshots | 0.125 |  | info |  |
| field NRMSE | AB+CB | snapshots t > 0, without the 1 inflow node | 0.0819 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | AB+CB | snapshots t > 0 | 0.0812 |  | info |  |
| field NRMSE (with t = 0, info) | AB+CB | all snapshots, without inflow nodes | 0.0812 |  | info |  |
| ∫ΔM relative error | AB+CB | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.498 | <= 0.1 | ❌ | ∫ΔM CORE2D 2.328, PINN 1.169 |
| ∫ΔM relative error (all nodes, info) | AB+CB | t = 300 d | 0.613 |  | info | ∫ΔM CORE2D 3.198, PINN 1.237 |
| ΔM sign agreement | AB+CB | 149 significant points | 1 | >= 1 | ✅ |  |

## Models scored

| case | checkpoint |
|---|---|
| E1-1D | mineralreactions_equ\Case1\model\pinn_model.pt |
| E2-1D | mineralreactions_equ\Case2\model\pinn_model.pt |
| E3-1D | mineralreactions_equ\Case3\model\pinn_model.pt |

E3: the De Simoni rate gives total precipitation only; scored against CORE2D AB + CB.
