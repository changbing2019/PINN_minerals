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
| K2-1D | 31 | 24 | **FAIL** |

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
| node NRMSE | A+ | node 21 (x=2) | 0.676 | <= 0.05 | ❌ |  |
| node NSE | A+ | node 21 (x=2) | -64.3 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 21 (x=2) | 0.0161 | <= 0.1 | ✅ | t50 CORE2D 27.6 d, PINN 27.1 d |
| node NRMSE | A+ | node 42 (x=4) | 0.402 | <= 0.05 | ❌ |  |
| node NSE | A+ | node 42 (x=4) | -3.65 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 42 (x=4) | 0.0401 | <= 0.1 | ✅ | t50 CORE2D 48.2 d, PINN 46.2 d |
| node NRMSE | A+ | node 71 (x=7) | 0.125 | <= 0.05 | ❌ |  |
| node NSE | A+ | node 71 (x=7) | 0.845 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 71 (x=7) | 0.0742 | <= 0.1 | ✅ | t50 CORE2D 79.6 d, PINN 73.7 d |
| node NRMSE | B-2 | node 21 (x=2) | 0.0821 | <= 0.05 | ❌ |  |
| node NSE | B-2 | node 21 (x=2) | 0.775 | >= 0.95 | ❌ |  |
| t50 relative error | B-2 | node 21 (x=2) | 0.121 | <= 0.1 | ❌ | t50 CORE2D 13.3 d, PINN 14.9 d |
| node NRMSE | B-2 | node 42 (x=4) | 0.0563 | <= 0.05 | ❌ |  |
| node NSE | B-2 | node 42 (x=4) | 0.948 | >= 0.95 | ❌ |  |
| t50 relative error | B-2 | node 42 (x=4) | 0.0599 | <= 0.1 | ✅ | t50 CORE2D 31.5 d, PINN 33.4 d |
| node NRMSE | B-2 | node 71 (x=7) | 0.0317 | <= 0.05 | ✅ |  |
| node NSE | B-2 | node 71 (x=7) | 0.99 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 71 (x=7) | 0.0402 | <= 0.1 | ✅ | t50 CORE2D 60.1 d, PINN 62.5 d |
| node NRMSE | A2B | node 21 (x=2) | 0.478 | <= 0.1 | ❌ |  |
| node NSE | A2B | node 21 (x=2) | -3.18 | >= 0.9 | ❌ |  |
| node NRMSE | A2B | node 42 (x=4) | 0.326 | <= 0.1 | ❌ |  |
| node NSE | A2B | node 42 (x=4) | -2.78 | >= 0.9 | ❌ |  |
| node NRMSE | A2B | node 71 (x=7) | 0.18 | <= 0.1 | ❌ |  |
| node NSE | A2B | node 71 (x=7) | -3.17 | >= 0.9 | ❌ |  |
| field NRMSE | A+ | all snapshots | 0.484 | <= 0.05 | ❌ |  |
| field NRMSE | B-2 | all snapshots | 0.0627 | <= 0.05 | ❌ |  |
| field NRMSE | A2B | all snapshots | 0.342 | <= 0.1 | ❌ |  |
| ∫ΔM relative error | A2B | t = 300 d | 1.2 | <= 0.1 | ❌ | ∫ΔM CORE2D -1.118, PINN 0.2205 |
| ΔM sign agreement | A2B | 2183 significant points | 0 | >= 1 | ❌ |  |
| PINN RMSE / kinetic signal | A+ | all snapshots | 0.879 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0402, PINN RMSE 0.0353 |
| PINN RMSE / kinetic signal | B-2 | all snapshots | 1.25 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0201, PINN RMSE 0.0251 |

## Models scored

| case | checkpoint / status |
|---|---|
| K2-1D | mineralreaction_kin\models_K2_k1e-3\model_final.pt |
