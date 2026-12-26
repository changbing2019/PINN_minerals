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
| K1-2D-Da0.1 | 31 | 10 | **FAIL** |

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
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.0119 | <= 0.0503 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.948 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 0.688 | <= 0.1 | ❌ | t50 CORE2D 4.1 d, PINN 7.0 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.0116 | <= 0.0503 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 0.976 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.229 | <= 0.1 | ❌ | t50 CORE2D 18.0 d, PINN 13.8 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.0194 | <= 0.0503 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 0.963 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.141 | <= 0.1 | ❌ | t50 CORE2D 38.7 d, PINN 33.3 d |
| node NRMSE | B- | node 221 (x=2, y=2) | 0.0128 | <= 0.0503 | ✅ |  |
| node NSE | B- | node 221 (x=2, y=2) | 0.931 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 221 (x=2, y=2) | 0.957 | <= 0.1 | ❌ | t50 CORE2D 3.9 d, PINN 7.6 d |
| node NRMSE | B- | node 431 (x=4, y=2) | 0.00835 | <= 0.0503 | ✅ |  |
| node NSE | B- | node 431 (x=4, y=2) | 0.984 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 431 (x=4, y=2) | 0.133 | <= 0.1 | ❌ | t50 CORE2D 16.4 d, PINN 14.2 d |
| node NRMSE | B- | node 746 (x=7, y=2) | 0.0133 | <= 0.0503 | ✅ |  |
| node NSE | B- | node 746 (x=7, y=2) | 0.976 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 746 (x=7, y=2) | 0.181 | <= 0.1 | ❌ | t50 CORE2D 36.6 d, PINN 30.0 d |
| node NRMSE | AB | node 221 (x=2, y=2) | 0.0303 | <= 0.1 | ✅ |  |
| node NSE | AB | node 221 (x=2, y=2) | 0.988 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 431 (x=4, y=2) | 0.00227 | <= 0.1 | ✅ |  |
| node NSE | AB | node 431 (x=4, y=2) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 746 (x=7, y=2) | 0.01 | <= 0.1 | ✅ |  |
| node NSE | AB | node 746 (x=7, y=2) | 0.997 | >= 0.9 | ✅ |  |
| field NRMSE | A+ | all snapshots | 0.0261 | <= 0.0503 | ✅ |  |
| field NRMSE | B- | all snapshots | 0.0226 | <= 0.0503 | ✅ |  |
| field NRMSE | AB | all snapshots | 0.046 | <= 0.1 | ✅ |  |
| ∫ΔM relative error | AB | t = 300 d | 0.00957 | <= 0.1 | ✅ | ∫ΔM CORE2D 1.753, PINN 1.769 |
| ΔM sign agreement | AB | 54958 significant points | 0.999 | >= 1 | ❌ |  |
| PINN RMSE / kinetic signal | A+ | all snapshots | 0.347 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0225, PINN RMSE 0.00782 |
| PINN RMSE / kinetic signal | B- | all snapshots | 0.302 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0225, PINN RMSE 0.00679 |

## Models scored

| case | checkpoint / status |
|---|---|
| K1-2D-Da0.1 | 2Dcases\kin\Case1\models_K1_k1e-3_ramp1_160k\phase2_model.pth |
