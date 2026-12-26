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
| K1-2D-Da0.1 | 31 | 14 | **FAIL** |

## K1-2D-Da0.1

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-3_disc_t | 0.000123 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-3_disc_t | 0.000118 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-3_disc_t | 0.000104 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-3_disc_x | 0.001 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-3_disc_x | 0.001 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-3_disc_x | 0.000786 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-3_disc_y | 0.0156 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-3_disc_y | 0.0156 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-3_disc_y | 0.00585 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | sum = estimate | 0.0168 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | B- | sum = estimate | 0.0168 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | AB | sum = estimate | 0.00674 |  | info | thresholds relaxed to 3x this where larger |
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.0176 | <= 0.0503 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.886 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 1.01 | <= 0.1 | ❌ | t50 CORE2D 4.1 d, PINN 8.3 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.0172 | <= 0.0503 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 0.947 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.201 | <= 0.1 | ❌ | t50 CORE2D 18.0 d, PINN 14.4 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.0233 | <= 0.0503 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 0.947 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.225 | <= 0.1 | ❌ | t50 CORE2D 38.7 d, PINN 30.0 d |
| node NRMSE | B- | node 221 (x=2, y=2) | 0.0174 | <= 0.0503 | ✅ |  |
| node NSE | B- | node 221 (x=2, y=2) | 0.872 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 221 (x=2, y=2) | 1.27 | <= 0.1 | ❌ | t50 CORE2D 3.9 d, PINN 8.9 d |
| node NRMSE | B- | node 431 (x=4, y=2) | 0.0113 | <= 0.0503 | ✅ |  |
| node NSE | B- | node 431 (x=4, y=2) | 0.971 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 431 (x=4, y=2) | 0.116 | <= 0.1 | ❌ | t50 CORE2D 16.4 d, PINN 14.5 d |
| node NRMSE | B- | node 746 (x=7, y=2) | 0.017 | <= 0.0503 | ✅ |  |
| node NSE | B- | node 746 (x=7, y=2) | 0.961 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 746 (x=7, y=2) | 0.286 | <= 0.1 | ❌ | t50 CORE2D 36.6 d, PINN 26.1 d |
| node NRMSE | AB | node 221 (x=2, y=2) | 0.0435 | <= 0.1 | ✅ |  |
| node NSE | AB | node 221 (x=2, y=2) | 0.974 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 431 (x=4, y=2) | 0.0411 | <= 0.1 | ✅ |  |
| node NSE | AB | node 431 (x=4, y=2) | 0.967 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 746 (x=7, y=2) | 0.0364 | <= 0.1 | ✅ |  |
| node NSE | AB | node 746 (x=7, y=2) | 0.965 | >= 0.9 | ✅ |  |
| field NRMSE | A+ | all snapshots | 0.0333 | <= 0.0503 | ✅ |  |
| field NRMSE | B- | all snapshots | 0.0319 | <= 0.0503 | ✅ |  |
| field NRMSE | AB | all snapshots | 0.0623 | <= 0.1 | ✅ |  |
| ∫ΔM relative error | AB | t = 300 d | 0.102 | <= 0.1 | ❌ | ∫ΔM CORE2D 1.753, PINN 1.932 |
| ΔM sign agreement | AB | 54958 significant points | 0.999 | >= 1 | ❌ |  |
| PINN RMSE / kinetic signal | A+ | all snapshots | 0.444 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0225, PINN RMSE 0.01 |
| PINN RMSE / kinetic signal | B- | all snapshots | 0.426 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0225, PINN RMSE 0.00958 |

## Models scored

| case | checkpoint / status |
|---|---|
| K1-2D-Da0.1 | 2Dcases\kin\Case1\models_K1_k1e-3_rard_80k\phase2_model.pth |
