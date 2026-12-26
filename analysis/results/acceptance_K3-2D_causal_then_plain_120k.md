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
| K3-2D | 51 | 10 | **FAIL** |

## K3-2D

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| CORE2D discretization NRMSE (info) | A+ | K3_k1e-3_disc_t | 0.000113 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K3_k1e-3_disc_t | 0.000131 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | C+ | K3_k1e-3_disc_t | 8.91e-05 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K3_k1e-3_disc_t | 0.000139 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | CB | K3_k1e-3_disc_t | 7.16e-05 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K3_k1e-3_disc_x | 0.001 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K3_k1e-3_disc_x | 0.001 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | C+ | K3_k1e-3_disc_x | 0.001 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K3_k1e-3_disc_x | 0.000795 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | CB | K3_k1e-3_disc_x | 0.000953 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K3_k1e-3_disc_y | 0.0156 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K3_k1e-3_disc_y | 0.0157 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | C+ | K3_k1e-3_disc_y | 0.0156 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K3_k1e-3_disc_y | 0.0059 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | CB | K3_k1e-3_disc_y | 0.00656 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | sum = estimate | 0.0168 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | B- | sum = estimate | 0.0168 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | C+ | sum = estimate | 0.0167 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | AB | sum = estimate | 0.00683 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | CB | sum = estimate | 0.00759 |  | info | thresholds relaxed to 3x this where larger |
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.0122 | <= 0.0503 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.937 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 0.799 | <= 0.1 | ❌ | t50 CORE2D 3.9 d, PINN 7.0 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.0127 | <= 0.0503 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 0.964 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.0877 | <= 0.1 | ✅ | t50 CORE2D 16.5 d, PINN 15.0 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.0198 | <= 0.0503 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 0.947 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.0242 | <= 0.1 | ✅ | t50 CORE2D 36.7 d, PINN 37.6 d |
| node NRMSE | B- | node 221 (x=2, y=2) | 0.0117 | <= 0.0504 | ✅ |  |
| node NSE | B- | node 221 (x=2, y=2) | 0.952 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 221 (x=2, y=2) | 0.676 | <= 0.1 | ❌ | t50 CORE2D 4.2 d, PINN 7.0 d |
| node NRMSE | B- | node 431 (x=4, y=2) | 0.0136 | <= 0.0504 | ✅ |  |
| node NSE | B- | node 431 (x=4, y=2) | 0.969 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 431 (x=4, y=2) | 0.0788 | <= 0.1 | ✅ | t50 CORE2D 18.0 d, PINN 16.6 d |
| node NRMSE | B- | node 746 (x=7, y=2) | 0.0189 | <= 0.0504 | ✅ |  |
| node NSE | B- | node 746 (x=7, y=2) | 0.967 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 746 (x=7, y=2) | 0.0676 | <= 0.1 | ✅ | t50 CORE2D 38.5 d, PINN 41.1 d |
| node NRMSE | C+ | node 221 (x=2, y=2) | 0.0137 | <= 0.0502 | ✅ |  |
| node NSE | C+ | node 221 (x=2, y=2) | 0.877 | >= 0.95 | ❌ |  |
| t50 relative error | C+ | node 221 (x=2, y=2) | 1.25 | <= 0.1 | ❌ | t50 CORE2D 3.4 d, PINN 7.6 d |
| node NRMSE | C+ | node 431 (x=4, y=2) | 0.00773 | <= 0.0502 | ✅ |  |
| node NSE | C+ | node 431 (x=4, y=2) | 0.974 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 431 (x=4, y=2) | 0.0484 | <= 0.1 | ✅ | t50 CORE2D 15.2 d, PINN 16.0 d |
| node NRMSE | C+ | node 746 (x=7, y=2) | 0.0127 | <= 0.0502 | ✅ |  |
| node NSE | C+ | node 746 (x=7, y=2) | 0.954 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 746 (x=7, y=2) | 0.0979 | <= 0.1 | ✅ | t50 CORE2D 40.1 d, PINN 44.0 d |
| node NRMSE | AB | node 221 (x=2, y=2) | 0.0119 | <= 0.1 | ✅ |  |
| node NSE | AB | node 221 (x=2, y=2) | 0.998 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 431 (x=4, y=2) | 0.00631 | <= 0.1 | ✅ |  |
| node NSE | AB | node 431 (x=4, y=2) | 0.999 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 746 (x=7, y=2) | 0.0284 | <= 0.1 | ✅ |  |
| node NSE | AB | node 746 (x=7, y=2) | 0.976 | >= 0.9 | ✅ |  |
| node NRMSE | CB | node 221 (x=2, y=2) | 0.0272 | <= 0.1 | ✅ |  |
| node NSE | CB | node 221 (x=2, y=2) | 0.98 | >= 0.9 | ✅ |  |
| node NRMSE | CB | node 431 (x=4, y=2) | 0.0108 | <= 0.1 | ✅ |  |
| node NSE | CB | node 431 (x=4, y=2) | 0.985 | >= 0.9 | ✅ |  |
| node NRMSE | CB | node 746 (x=7, y=2) | 0.00253 | <= 0.1 | ✅ |  |
| node NSE | CB | node 746 (x=7, y=2) | 0.993 | >= 0.9 | ✅ |  |
| field NRMSE | A+ | all snapshots | 0.0289 | <= 0.0503 | ✅ |  |
| field NRMSE | B- | all snapshots | 0.0282 | <= 0.0504 | ✅ |  |
| field NRMSE | C+ | all snapshots | 0.029 | <= 0.0502 | ✅ |  |
| field NRMSE | AB | all snapshots | 0.0481 | <= 0.1 | ✅ |  |
| field NRMSE | CB | all snapshots | 0.0563 | <= 0.1 | ✅ |  |
| ∫ΔM relative error | AB | t = 300 d | 0.0376 | <= 0.1 | ✅ | ∫ΔM CORE2D 1.676, PINN 1.613 |
| ΔM sign agreement | AB | 54869 significant points | 0.999 | >= 1 | ❌ |  |
| ∫ΔM relative error | CB | t = 300 d | 0.0495 | <= 0.1 | ✅ | ∫ΔM CORE2D 1.221, PINN 1.281 |
| ΔM sign agreement | CB | 38551 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | all snapshots | 0.401 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0216, PINN RMSE 0.00867 |
| PINN RMSE / kinetic signal | B- | all snapshots | 0.393 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0215, PINN RMSE 0.00845 |
| PINN RMSE / kinetic signal | C+ | all snapshots | 1 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.00087, PINN RMSE 0.00087 |

## Models scored

| case | checkpoint / status |
|---|---|
| K3-2D | 2Dcases\kin\Case3\models_K3_k1e-3_causal_then_plain_120k\phase2_model.pth |
