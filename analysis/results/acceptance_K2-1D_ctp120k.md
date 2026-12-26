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
| K2-1D | 31 | 0 | **PASS** |

## K2-1D

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| CORE2D discretization NRMSE (info) | A+ | K2_k1e-3_disc_t | 0.000805 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B-2 | K2_k1e-3_disc_t | 0.000447 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A2B | K2_k1e-3_disc_t | 9.69e-05 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K2_k1e-3_disc_x | 0.000572 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B-2 | K2_k1e-3_disc_x | 0.000301 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A2B | K2_k1e-3_disc_x | 8.96e-05 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | sum = estimate | 0.00138 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | B-2 | sum = estimate | 0.000748 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | A2B | sum = estimate | 0.000187 |  | info | thresholds relaxed to 3x this where larger |
| node NRMSE | A+ | node 21 (x=2) | 0.00152 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 21 (x=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 21 (x=2) | 0.0295 | <= 0.1 | ✅ | t50 CORE2D 27.6 d, PINN 28.4 d |
| node NRMSE | A+ | node 42 (x=4) | 0.00185 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 42 (x=4) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 42 (x=4) | 0.00466 | <= 0.1 | ✅ | t50 CORE2D 48.2 d, PINN 48.4 d |
| node NRMSE | A+ | node 71 (x=7) | 0.00415 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 71 (x=7) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 71 (x=7) | 0.00798 | <= 0.1 | ✅ | t50 CORE2D 79.6 d, PINN 80.2 d |
| node NRMSE | B-2 | node 21 (x=2) | 0.00483 | <= 0.05 | ✅ |  |
| node NSE | B-2 | node 21 (x=2) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 21 (x=2) | 0.0295 | <= 0.1 | ✅ | t50 CORE2D 13.3 d, PINN 13.7 d |
| node NRMSE | B-2 | node 42 (x=4) | 0.00344 | <= 0.05 | ✅ |  |
| node NSE | B-2 | node 42 (x=4) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 42 (x=4) | 0.0129 | <= 0.1 | ✅ | t50 CORE2D 31.5 d, PINN 31.9 d |
| node NRMSE | B-2 | node 71 (x=7) | 0.00366 | <= 0.05 | ✅ |  |
| node NSE | B-2 | node 71 (x=7) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 71 (x=7) | 0.00973 | <= 0.1 | ✅ | t50 CORE2D 60.1 d, PINN 60.7 d |
| node NRMSE | A2B | node 21 (x=2) | 0.00159 | <= 0.1 | ✅ |  |
| node NSE | A2B | node 21 (x=2) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | A2B | node 42 (x=4) | 0.000956 | <= 0.1 | ✅ |  |
| node NSE | A2B | node 42 (x=4) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | A2B | node 71 (x=7) | 0.0012 | <= 0.1 | ✅ |  |
| node NSE | A2B | node 71 (x=7) | 1 | >= 0.9 | ✅ |  |
| field NRMSE | A+ | all snapshots | 0.0114 | <= 0.05 | ✅ |  |
| field NRMSE | B-2 | all snapshots | 0.0115 | <= 0.05 | ✅ |  |
| field NRMSE | A2B | all snapshots | 0.0833 | <= 0.1 | ✅ |  |
| ∫ΔM relative error | A2B | t = 300 d | 0.0128 | <= 0.1 | ✅ | ∫ΔM CORE2D -1.118, PINN -1.132 |
| ΔM sign agreement | A2B | 2183 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | all snapshots | 0.0207 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0402, PINN RMSE 0.000831 |
| PINN RMSE / kinetic signal | B-2 | all snapshots | 0.228 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0201, PINN RMSE 0.00458 |

## Models scored

| case | checkpoint / status |
|---|---|
| K2-1D | mineralreaction_kin\models_K2_k1e-3_causal_then_plain_120k\model_final.pt |
