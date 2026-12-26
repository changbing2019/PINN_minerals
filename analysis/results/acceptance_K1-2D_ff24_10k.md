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
| K1-2D-Da0.1 | 31 | 31 | **FAIL** |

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
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.102 | <= 0.0503 | ❌ |  |
| node NSE | A+ | node 221 (x=2, y=2) | -2.77 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 34.2 | <= 0.1 | ❌ | t50 CORE2D 4.1 d, PINN 145.8 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.0776 | <= 0.0503 | ❌ |  |
| node NSE | A+ | node 431 (x=4, y=2) | -0.0678 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 7.12 | <= 0.1 | ❌ | t50 CORE2D 18.0 d, PINN 145.8 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.11 | <= 0.0503 | ❌ |  |
| node NSE | A+ | node 746 (x=7, y=2) | -0.189 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 2.76 | <= 0.1 | ❌ | t50 CORE2D 38.7 d, PINN 145.8 d |
| node NRMSE | B- | node 221 (x=2, y=2) | 0.183 | <= 0.0503 | ❌ |  |
| node NSE | B- | node 221 (x=2, y=2) | -13.1 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 221 (x=2, y=2) | 36.4 | <= 0.1 | ❌ | t50 CORE2D 3.9 d, PINN 146.1 d |
| node NRMSE | B- | node 431 (x=4, y=2) | 0.0936 | <= 0.0503 | ❌ |  |
| node NSE | B- | node 431 (x=4, y=2) | -0.99 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 431 (x=4, y=2) | 7.9 | <= 0.1 | ❌ | t50 CORE2D 16.4 d, PINN 146.1 d |
| node NRMSE | B- | node 746 (x=7, y=2) | 0.0872 | <= 0.0503 | ❌ |  |
| node NSE | B- | node 746 (x=7, y=2) | -0.0366 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 746 (x=7, y=2) | 2.99 | <= 0.1 | ❌ | t50 CORE2D 36.6 d, PINN 146.1 d |
| node NRMSE | AB | node 221 (x=2, y=2) | 0.369 | <= 0.1 | ❌ |  |
| node NSE | AB | node 221 (x=2, y=2) | -0.851 | >= 0.9 | ❌ |  |
| node NRMSE | AB | node 431 (x=4, y=2) | 0.257 | <= 0.1 | ❌ |  |
| node NSE | AB | node 431 (x=4, y=2) | -0.277 | >= 0.9 | ❌ |  |
| node NRMSE | AB | node 746 (x=7, y=2) | 0.168 | <= 0.1 | ❌ |  |
| node NSE | AB | node 746 (x=7, y=2) | 0.248 | >= 0.9 | ❌ |  |
| field NRMSE | A+ | all snapshots | 0.146 | <= 0.0503 | ❌ |  |
| field NRMSE | B- | all snapshots | 0.142 | <= 0.0503 | ❌ |  |
| field NRMSE | AB | all snapshots | 0.442 | <= 0.1 | ❌ |  |
| ∫ΔM relative error | AB | t = 300 d | 0.482 | <= 0.1 | ❌ | ∫ΔM CORE2D 1.753, PINN 0.9078 |
| ΔM sign agreement | AB | 54958 significant points | 0.665 | >= 1 | ❌ |  |
| PINN RMSE / kinetic signal | A+ | all snapshots | 1.95 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0225, PINN RMSE 0.0438 |
| PINN RMSE / kinetic signal | B- | all snapshots | 1.89 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0225, PINN RMSE 0.0425 |

## Models scored

| case | checkpoint / status |
|---|---|
| K1-2D-Da0.1 | 2Dcases\kin\Case1\models_K1_k1e-3_ff24_10k\phase2_model.pth |
