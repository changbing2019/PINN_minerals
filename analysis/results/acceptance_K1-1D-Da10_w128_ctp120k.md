# PINN acceptance against CORE2D

Criteria (fixed in `analysis/acceptance.py`):

- `node_nrmse`: {'solute': 0.05, 'mineral': 0.1}
- `node_nse`: {'solute': 0.95, 'mineral': 0.9}
- `field_nrmse`: {'solute': 0.05, 'mineral': 0.1}
- `integral_rel_err`: 0.1
- `t50_rel_err`: 0.1
- `sign_agreement`: 1.0
- thresholds relaxed to 3× the CORE2D discretization error where that is larger
- PINN field RMSE ≤ 1/3 of the kinetic-vs-equilibrium signal

## Summary

| case | checks | failed | verdict |
|---|---|---|---|
| K1-1D-Da10 | 28 | 8 | **FAIL** |

## K1-1D-Da10

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-1_disc_t | 0.000305 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-1_disc_t | 0.00028 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-1_disc_t | 1.03e-05 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-1_disc_x | 0.000928 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-1_disc_x | 0.00141 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-1_disc_x | 0.00126 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | sum = estimate | 0.00123 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | B- | sum = estimate | 0.00169 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | AB | sum = estimate | 0.00127 |  | info | thresholds relaxed to 3x this where larger |
| node NRMSE | A+ | node 21 (x=2) | 0.0147 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 21 (x=2) | 0.943 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 21 (x=2) | 0.348 | <= 0.1 | ❌ | t50 CORE2D 12.9 d, PINN 17.3 d |
| node NRMSE | A+ | node 42 (x=4) | 0.0112 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 42 (x=4) | 0.984 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 42 (x=4) | 0.135 | <= 0.1 | ❌ | t50 CORE2D 31.7 d, PINN 35.9 d |
| node NRMSE | A+ | node 71 (x=7) | 0.00844 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 71 (x=7) | 0.995 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 71 (x=7) | 0.0747 | <= 0.1 | ✅ | t50 CORE2D 60.5 d, PINN 65.0 d |
| node NRMSE | B- | node 21 (x=2) | 0.00973 | <= 0.05 | ✅ |  |
| node NSE | B- | node 21 (x=2) | 0.949 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 21 (x=2) | 0.246 | <= 0.1 | ❌ | t50 CORE2D 15.4 d, PINN 19.1 d |
| node NRMSE | B- | node 42 (x=4) | 0.00762 | <= 0.05 | ✅ |  |
| node NSE | B- | node 42 (x=4) | 0.986 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 42 (x=4) | 0.129 | <= 0.1 | ❌ | t50 CORE2D 33.5 d, PINN 37.8 d |
| node NRMSE | B- | node 71 (x=7) | 0.00575 | <= 0.05 | ✅ |  |
| node NSE | B- | node 71 (x=7) | 0.995 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 71 (x=7) | 0.0654 | <= 0.1 | ✅ | t50 CORE2D 63.4 d, PINN 67.5 d |
| node NRMSE | AB | node 21 (x=2) | 0.00129 | <= 0.1 | ✅ |  |
| node NRMSE | AB | node 42 (x=4) | 0.000811 | <= 0.1 | ✅ |  |
| node NRMSE | AB | node 71 (x=7) | 0.00016 | <= 0.1 | ✅ |  |
| field NRMSE | A+ | all snapshots | 0.0203 | <= 0.05 | ✅ |  |
| field NRMSE | B- | all snapshots | 0.0173 | <= 0.05 | ✅ |  |
| field NRMSE | AB | all snapshots | 0.111 | <= 0.1 | ❌ |  |
| ∫ΔM relative error | AB | t = 300 d | 0.204 | <= 0.1 | ❌ | ∫ΔM CORE2D -9.663, PINN -11.64 |
| ΔM sign agreement | AB | 345 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | all snapshots | 0.245 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0166, PINN RMSE 0.00407 |
| PINN RMSE / kinetic signal | B- | all snapshots | 0.138 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0166, PINN RMSE 0.00228 |

## Models scored

| case | checkpoint / status |
|---|---|
| K1-1D-Da10 | mineralreaction_kin\models_K1_k1e-1_w128_causal_then_plain_120k\model_final.pt |
