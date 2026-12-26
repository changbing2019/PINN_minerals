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
| K1-1D-Da0.1 | 31 | 3 | **FAIL** |

## K1-1D-Da0.1

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-3_disc_t | 0.000483 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-3_disc_t | 0.000605 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-3_disc_t | 8.43e-05 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-3_disc_x | 0.000339 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-3_disc_x | 0.000438 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-3_disc_x | 7.06e-05 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | sum = estimate | 0.000822 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | B- | sum = estimate | 0.00104 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | AB | sum = estimate | 0.000155 |  | info | thresholds relaxed to 3x this where larger |
| node NRMSE | A+ | node 21 (x=2) | 0.0275 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 21 (x=2) | 0.973 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 21 (x=2) | 0.21 | <= 0.1 | ❌ | t50 CORE2D 13.1 d, PINN 15.8 d |
| node NRMSE | A+ | node 42 (x=4) | 0.0192 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 42 (x=4) | 0.993 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 42 (x=4) | 0.083 | <= 0.1 | ✅ | t50 CORE2D 30.8 d, PINN 33.4 d |
| node NRMSE | A+ | node 71 (x=7) | 0.0139 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 71 (x=7) | 0.997 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 71 (x=7) | 0.0548 | <= 0.1 | ✅ | t50 CORE2D 58.8 d, PINN 62.0 d |
| node NRMSE | B- | node 21 (x=2) | 0.0319 | <= 0.05 | ✅ |  |
| node NSE | B- | node 21 (x=2) | 0.956 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 21 (x=2) | 0.337 | <= 0.1 | ❌ | t50 CORE2D 12.5 d, PINN 16.7 d |
| node NRMSE | B- | node 42 (x=4) | 0.0241 | <= 0.05 | ✅ |  |
| node NSE | B- | node 42 (x=4) | 0.984 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 42 (x=4) | 0.132 | <= 0.1 | ❌ | t50 CORE2D 29.1 d, PINN 33.0 d |
| node NRMSE | B- | node 71 (x=7) | 0.0177 | <= 0.05 | ✅ |  |
| node NSE | B- | node 71 (x=7) | 0.992 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 71 (x=7) | 0.0963 | <= 0.1 | ✅ | t50 CORE2D 54.8 d, PINN 60.1 d |
| node NRMSE | AB | node 21 (x=2) | 0.0102 | <= 0.1 | ✅ |  |
| node NSE | AB | node 21 (x=2) | 0.999 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 42 (x=4) | 0.0106 | <= 0.1 | ✅ |  |
| node NSE | AB | node 42 (x=4) | 0.998 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 71 (x=7) | 0.0093 | <= 0.1 | ✅ |  |
| node NSE | AB | node 71 (x=7) | 0.998 | >= 0.9 | ✅ |  |
| field NRMSE | A+ | all snapshots | 0.0265 | <= 0.05 | ✅ |  |
| field NRMSE | B- | all snapshots | 0.0308 | <= 0.05 | ✅ |  |
| field NRMSE | AB | all snapshots | 0.0824 | <= 0.1 | ✅ |  |
| ∫ΔM relative error | AB | t = 300 d | 0.0042 | <= 0.1 | ✅ | ∫ΔM CORE2D -1.473, PINN -1.466 |
| ΔM sign agreement | AB | 2462 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | all snapshots | 0.0572 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0929, PINN RMSE 0.00531 |
| PINN RMSE / kinetic signal | B- | all snapshots | 0.0332 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0929, PINN RMSE 0.00308 |

## Models scored

| case | checkpoint / status |
|---|---|
| K1-1D-Da0.1 | mineralreaction_kin\models_K1_k1e-3_p2only_10k\model_final.pt |
