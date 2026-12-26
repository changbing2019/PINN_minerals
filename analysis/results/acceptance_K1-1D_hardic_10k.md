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
| K1-1D-Da0.1 | 31 | 20 | **FAIL** |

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
| node NRMSE | A+ | node 21 (x=2) | 0.166 | <= 0.05 | ❌ |  |
| node NSE | A+ | node 21 (x=2) | 0.00019 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 21 (x=2) | 1.89 | <= 0.1 | ❌ | t50 CORE2D 13.1 d, PINN 37.7 d |
| node NRMSE | A+ | node 42 (x=4) | 0.134 | <= 0.05 | ❌ |  |
| node NSE | A+ | node 42 (x=4) | 0.649 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 42 (x=4) | 0.826 | <= 0.1 | ❌ | t50 CORE2D 30.8 d, PINN 56.3 d |
| node NRMSE | A+ | node 71 (x=7) | 0.106 | <= 0.05 | ❌ |  |
| node NSE | A+ | node 71 (x=7) | 0.842 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 71 (x=7) | 0.449 | <= 0.1 | ❌ | t50 CORE2D 58.8 d, PINN 85.1 d |
| node NRMSE | B- | node 21 (x=2) | 0.169 | <= 0.05 | ❌ |  |
| node NSE | B- | node 21 (x=2) | -0.239 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 21 (x=2) | 2.1 | <= 0.1 | ❌ | t50 CORE2D 12.5 d, PINN 38.7 d |
| node NRMSE | B- | node 42 (x=4) | 0.134 | <= 0.05 | ❌ |  |
| node NSE | B- | node 42 (x=4) | 0.514 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 42 (x=4) | 0.973 | <= 0.1 | ❌ | t50 CORE2D 29.1 d, PINN 57.5 d |
| node NRMSE | B- | node 71 (x=7) | 0.0968 | <= 0.05 | ❌ |  |
| node NSE | B- | node 71 (x=7) | 0.757 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 71 (x=7) | 0.56 | <= 0.1 | ❌ | t50 CORE2D 54.8 d, PINN 85.5 d |
| node NRMSE | AB | node 21 (x=2) | 0.0663 | <= 0.1 | ✅ |  |
| node NSE | AB | node 21 (x=2) | 0.938 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 42 (x=4) | 0.0601 | <= 0.1 | ✅ |  |
| node NSE | AB | node 42 (x=4) | 0.936 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 71 (x=7) | 0.0509 | <= 0.1 | ✅ |  |
| node NSE | AB | node 71 (x=7) | 0.93 | >= 0.9 | ✅ |  |
| field NRMSE | A+ | all snapshots | 0.138 | <= 0.05 | ❌ |  |
| field NRMSE | B- | all snapshots | 0.136 | <= 0.05 | ❌ |  |
| field NRMSE | AB | all snapshots | 0.0941 | <= 0.1 | ✅ |  |
| ∫ΔM relative error | AB | t = 300 d | 0.0722 | <= 0.1 | ✅ | ∫ΔM CORE2D -1.473, PINN -1.366 |
| ΔM sign agreement | AB | 2462 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | all snapshots | 0.298 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0929, PINN RMSE 0.0277 |
| PINN RMSE / kinetic signal | B- | all snapshots | 0.147 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0929, PINN RMSE 0.0136 |

## Models scored

| case | checkpoint / status |
|---|---|
| K1-1D-Da0.1 | mineralreaction_kin\models_K1_k1e-3_hardic_10k\model_final.pt |
