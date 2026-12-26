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
| K1-2D-Da10 | 29 | 13 | **FAIL** |

## K1-2D-Da10

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-1_disc_t | 0.000151 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-1_disc_t | 9e-05 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-1_disc_t | 3.46e-05 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-1_disc_x | 0.00101 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-1_disc_x | 0.000995 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-1_disc_x | 0.00132 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-1_disc_y | 0.0157 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-1_disc_y | 0.0156 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-1_disc_y | 0.00797 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | sum = estimate | 0.0168 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | B- | sum = estimate | 0.0167 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | AB | sum = estimate | 0.00932 |  | info | thresholds relaxed to 3x this where larger |
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.0144 | <= 0.0505 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.943 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 0.523 | <= 0.1 | ❌ | t50 CORE2D 4.0 d, PINN 6.1 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.0185 | <= 0.0505 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 0.956 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.057 | <= 0.1 | ✅ | t50 CORE2D 16.0 d, PINN 16.9 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.0306 | <= 0.0505 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 0.933 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.134 | <= 0.1 | ❌ | t50 CORE2D 35.6 d, PINN 40.4 d |
| node NRMSE | B- | node 221 (x=2, y=2) | 0.01 | <= 0.0501 | ✅ |  |
| node NSE | B- | node 221 (x=2, y=2) | 0.939 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 221 (x=2, y=2) | 0.822 | <= 0.1 | ❌ | t50 CORE2D 4.0 d, PINN 7.3 d |
| node NRMSE | B- | node 431 (x=4, y=2) | 0.0128 | <= 0.0501 | ✅ |  |
| node NSE | B- | node 431 (x=4, y=2) | 0.942 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 431 (x=4, y=2) | 0.0925 | <= 0.1 | ✅ | t50 CORE2D 19.5 d, PINN 21.3 d |
| node NRMSE | B- | node 746 (x=7, y=2) | 0.0207 | <= 0.0501 | ✅ |  |
| node NSE | B- | node 746 (x=7, y=2) | 0.909 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 746 (x=7, y=2) | 0.227 | <= 0.1 | ❌ | t50 CORE2D 41.9 d, PINN 51.4 d |
| node NRMSE | AB | node 221 (x=2, y=2) | 0.00391 | <= 0.1 | ✅ |  |
| node NSE | AB | node 221 (x=2, y=2) | 0.997 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 431 (x=4, y=2) | 0.00157 | <= 0.1 | ✅ |  |
| node NRMSE | AB | node 746 (x=7, y=2) | 0.000419 | <= 0.1 | ✅ |  |
| field NRMSE | A+ | all snapshots | 0.0354 | <= 0.0505 | ✅ |  |
| field NRMSE | B- | all snapshots | 0.0302 | <= 0.0501 | ✅ |  |
| field NRMSE | AB | all snapshots | 0.0603 | <= 0.1 | ✅ |  |
| ∫ΔM relative error | AB | t = 300 d | 0.171 | <= 0.1 | ❌ | ∫ΔM CORE2D 16.19, PINN 18.96 |
| ΔM sign agreement | AB | 13664 significant points | 0.999 | >= 1 | ❌ |  |
| PINN RMSE / kinetic signal | A+ | all snapshots | 2.53 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.00419, PINN RMSE 0.0106 |
| PINN RMSE / kinetic signal | B- | all snapshots | 2.16 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.00419, PINN RMSE 0.00906 |

## Models scored

| case | checkpoint / status |
|---|---|
| K1-2D-Da10 | 2Dcases\kin\Case1\models_K1_k1e-1_causal_then_plain_120k\phase2_model.pth |
