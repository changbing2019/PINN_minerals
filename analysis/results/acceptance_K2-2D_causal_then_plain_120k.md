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
| K2-2D | 31 | 11 | **FAIL** |

## K2-2D

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| CORE2D discretization NRMSE (info) | A+ | K2_k1e-3_disc_t | 0.000105 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B-2 | K2_k1e-3_disc_t | 0.000123 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A2B | K2_k1e-3_disc_t | 4.13e-05 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K2_k1e-3_disc_x | 0.001 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B-2 | K2_k1e-3_disc_x | 0.001 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A2B | K2_k1e-3_disc_x | 0.000879 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K2_k1e-3_disc_y | 0.0156 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B-2 | K2_k1e-3_disc_y | 0.0156 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A2B | K2_k1e-3_disc_y | 0.00638 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | sum = estimate | 0.0168 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | B-2 | sum = estimate | 0.0168 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | A2B | sum = estimate | 0.0073 |  | info | thresholds relaxed to 3x this where larger |
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.0185 | <= 0.0503 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.782 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 1.4 | <= 0.1 | ❌ | t50 CORE2D 3.4 d, PINN 8.1 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.00846 | <= 0.0503 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 0.968 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.0181 | <= 0.1 | ✅ | t50 CORE2D 13.4 d, PINN 13.7 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.021 | <= 0.0503 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 0.853 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.133 | <= 0.1 | ❌ | t50 CORE2D 33.8 d, PINN 29.3 d |
| node NRMSE | B-2 | node 221 (x=2, y=2) | 0.013 | <= 0.0503 | ✅ |  |
| node NSE | B-2 | node 221 (x=2, y=2) | 0.938 | >= 0.95 | ❌ |  |
| t50 relative error | B-2 | node 221 (x=2, y=2) | 0.808 | <= 0.1 | ❌ | t50 CORE2D 4.1 d, PINN 7.5 d |
| node NRMSE | B-2 | node 431 (x=4, y=2) | 0.0166 | <= 0.0503 | ✅ |  |
| node NSE | B-2 | node 431 (x=4, y=2) | 0.95 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 431 (x=4, y=2) | 0.199 | <= 0.1 | ❌ | t50 CORE2D 17.7 d, PINN 14.1 d |
| node NRMSE | B-2 | node 746 (x=7, y=2) | 0.03 | <= 0.0503 | ✅ |  |
| node NSE | B-2 | node 746 (x=7, y=2) | 0.909 | >= 0.95 | ❌ |  |
| t50 relative error | B-2 | node 746 (x=7, y=2) | 0.101 | <= 0.1 | ❌ | t50 CORE2D 38.1 d, PINN 34.3 d |
| node NRMSE | A2B | node 221 (x=2, y=2) | 0.0451 | <= 0.1 | ✅ |  |
| node NSE | A2B | node 221 (x=2, y=2) | 0.953 | >= 0.9 | ✅ |  |
| node NRMSE | A2B | node 431 (x=4, y=2) | 0.00294 | <= 0.1 | ✅ |  |
| node NSE | A2B | node 431 (x=4, y=2) | 0.999 | >= 0.9 | ✅ |  |
| node NRMSE | A2B | node 746 (x=7, y=2) | 0.00961 | <= 0.1 | ✅ |  |
| node NSE | A2B | node 746 (x=7, y=2) | 0.979 | >= 0.9 | ✅ |  |
| field NRMSE | A+ | all snapshots | 0.0344 | <= 0.0503 | ✅ |  |
| field NRMSE | B-2 | all snapshots | 0.0343 | <= 0.0503 | ✅ |  |
| field NRMSE | A2B | all snapshots | 0.0477 | <= 0.1 | ✅ |  |
| ∫ΔM relative error | A2B | t = 300 d | 0.00501 | <= 0.1 | ✅ | ∫ΔM CORE2D 2.22, PINN 2.209 |
| ΔM sign agreement | A2B | 49597 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | all snapshots | 0.392 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0108, PINN RMSE 0.00425 |
| PINN RMSE / kinetic signal | B-2 | all snapshots | 2.53 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.00542, PINN RMSE 0.0137 |

## Models scored

| case | checkpoint / status |
|---|---|
| K2-2D | 2Dcases\kin\Case2\models_K2_k1e-3_causal_then_plain_120k\phase2_model.pth |
