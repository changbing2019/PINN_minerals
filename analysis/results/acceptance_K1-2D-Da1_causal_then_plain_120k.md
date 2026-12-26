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
| K1-2D-Da1 | 31 | 8 | **FAIL** |

## K1-2D-Da1

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-2_disc_t | 0.000134 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-2_disc_t | 0.000109 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-2_disc_t | 5.1e-05 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-2_disc_x | 0.001 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-2_disc_x | 0.001 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-2_disc_x | 0.000923 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-2_disc_y | 0.0157 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-2_disc_y | 0.0156 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-2_disc_y | 0.00649 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | sum = estimate | 0.0168 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | B- | sum = estimate | 0.0168 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | AB | sum = estimate | 0.00746 |  | info | thresholds relaxed to 3x this where larger |
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.0111 | <= 0.0504 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.963 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 0.268 | <= 0.1 | ❌ | t50 CORE2D 4.4 d, PINN 5.6 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.0184 | <= 0.0504 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 0.953 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.119 | <= 0.1 | ❌ | t50 CORE2D 18.2 d, PINN 16.0 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.0307 | <= 0.0504 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 0.931 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.0326 | <= 0.1 | ✅ | t50 CORE2D 37.4 d, PINN 38.6 d |
| node NRMSE | B- | node 221 (x=2, y=2) | 0.00892 | <= 0.0503 | ✅ |  |
| node NSE | B- | node 221 (x=2, y=2) | 0.958 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 221 (x=2, y=2) | 0.413 | <= 0.1 | ❌ | t50 CORE2D 3.6 d, PINN 5.1 d |
| node NRMSE | B- | node 431 (x=4, y=2) | 0.012 | <= 0.0503 | ✅ |  |
| node NSE | B- | node 431 (x=4, y=2) | 0.954 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 431 (x=4, y=2) | 0.0948 | <= 0.1 | ✅ | t50 CORE2D 15.8 d, PINN 14.3 d |
| node NRMSE | B- | node 746 (x=7, y=2) | 0.0206 | <= 0.0503 | ✅ |  |
| node NSE | B- | node 746 (x=7, y=2) | 0.915 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 746 (x=7, y=2) | 0.0667 | <= 0.1 | ✅ | t50 CORE2D 38.4 d, PINN 41.0 d |
| node NRMSE | AB | node 221 (x=2, y=2) | 0.00386 | <= 0.1 | ✅ |  |
| node NSE | AB | node 221 (x=2, y=2) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 431 (x=4, y=2) | 0.0059 | <= 0.1 | ✅ |  |
| node NSE | AB | node 431 (x=4, y=2) | 0.997 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 746 (x=7, y=2) | 0.00264 | <= 0.1 | ✅ |  |
| node NSE | AB | node 746 (x=7, y=2) | 0.997 | >= 0.9 | ✅ |  |
| field NRMSE | A+ | all snapshots | 0.0336 | <= 0.0504 | ✅ |  |
| field NRMSE | B- | all snapshots | 0.0267 | <= 0.0503 | ✅ |  |
| field NRMSE | AB | all snapshots | 0.0441 | <= 0.1 | ✅ |  |
| ∫ΔM relative error | AB | t = 300 d | 0.0282 | <= 0.1 | ✅ | ∫ΔM CORE2D 7.405, PINN 7.613 |
| ΔM sign agreement | AB | 47781 significant points | 1 | >= 1 | ❌ |  |
| PINN RMSE / kinetic signal | A+ | all snapshots | 0.909 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0111, PINN RMSE 0.0101 |
| PINN RMSE / kinetic signal | B- | all snapshots | 0.722 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0111, PINN RMSE 0.008 |

## Models scored

| case | checkpoint / status |
|---|---|
| K1-2D-Da1 | 2Dcases\kin\Case1\models_K1_k1e-2_causal_then_plain_120k\phase2_model.pth |
