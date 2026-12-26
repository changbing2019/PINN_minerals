# PINN acceptance against CORE2D

Criteria (fixed in `analysis/acceptance.py`):

- `node_nrmse`: {'solute': 0.05, 'mineral': 0.1}
- `node_nse`: {'solute': 0.95, 'mineral': 0.9}
- `field_nrmse`: {'solute': 0.05, 'mineral': 0.1}
- `integral_rel_err`: 0.1
- `t50_rel_err`: 0.1
- `sign_agreement`: 1.0
- thresholds relaxed to 3× the CORE2D discretization error where that is larger
- mineral field NRMSE, ∫ΔM and sign agreement are scored without CORE2D's inflow nodes (x = min x, never reacted by CORE2D); all-node values are listed as info rows
- field NRMSE, the kinetic-signal ratio and the discretization estimate use the snapshots with t > 0 (CORE2D's t = 0 snapshot already holds inflow water on the inflow nodes); values with t = 0 are listed as info rows
- PINN field RMSE ≤ 1/3 of the kinetic-vs-equilibrium signal

## Summary

| case | checks | failed | verdict |
|---|---|---|---|
| K3-2D | 51 | 13 | **FAIL** |

## K3-2D

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| CORE2D discretization NRMSE (info) | A+ | K3_k1e-3_disc_t | 0.000114 |  | info | 2 x difference from base run on 64260 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K3_k1e-3_disc_t | 0.000132 |  | info | 2 x difference from base run on 64260 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | C+ | K3_k1e-3_disc_t | 8.98e-05 |  | info | 2 x difference from base run on 64260 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K3_k1e-3_disc_t | 0.00014 |  | info | 2 x difference from base run on 64260 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | CB | K3_k1e-3_disc_t | 7.22e-05 |  | info | 2 x difference from base run on 64260 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K3_k1e-3_disc_x | 0.00101 |  | info | 1 x difference from base run on 32760 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K3_k1e-3_disc_x | 0.00101 |  | info | 1 x difference from base run on 32760 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | C+ | K3_k1e-3_disc_x | 0.00101 |  | info | 1 x difference from base run on 32760 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K3_k1e-3_disc_x | 0.000802 |  | info | 1 x difference from base run on 32760 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | CB | K3_k1e-3_disc_x | 0.000961 |  | info | 1 x difference from base run on 32760 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K3_k1e-3_disc_y | 0.0158 |  | info | 1 x difference from base run on 33660 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K3_k1e-3_disc_y | 0.0158 |  | info | 1 x difference from base run on 33660 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | C+ | K3_k1e-3_disc_y | 0.0158 |  | info | 1 x difference from base run on 33660 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K3_k1e-3_disc_y | 0.00595 |  | info | 1 x difference from base run on 33660 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | CB | K3_k1e-3_disc_y | 0.00662 |  | info | 1 x difference from base run on 33660 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | sum = estimate | 0.0169 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | B- | sum = estimate | 0.0169 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | C+ | sum = estimate | 0.0169 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | AB | sum = estimate | 0.00689 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | CB | sum = estimate | 0.00765 |  | info | thresholds relaxed to 3x this where larger |
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.011 | <= 0.0507 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.949 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 0.201 | <= 0.1 | ❌ | t50 CORE2D 3.9 d, PINN 4.7 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.0187 | <= 0.0507 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 0.921 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.0131 | <= 0.1 | ✅ | t50 CORE2D 16.5 d, PINN 16.3 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.0249 | <= 0.0507 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 0.917 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.0469 | <= 0.1 | ✅ | t50 CORE2D 36.7 d, PINN 38.4 d |
| node NRMSE | B- | node 221 (x=2, y=2) | 0.0069 | <= 0.0508 | ✅ |  |
| node NSE | B- | node 221 (x=2, y=2) | 0.983 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 221 (x=2, y=2) | 0.2 | <= 0.1 | ❌ | t50 CORE2D 4.2 d, PINN 5.0 d |
| node NRMSE | B- | node 431 (x=4, y=2) | 0.0119 | <= 0.0508 | ✅ |  |
| node NSE | B- | node 431 (x=4, y=2) | 0.976 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 431 (x=4, y=2) | 0.0238 | <= 0.1 | ✅ | t50 CORE2D 18.0 d, PINN 18.4 d |
| node NRMSE | B- | node 746 (x=7, y=2) | 0.0186 | <= 0.0508 | ✅ |  |
| node NSE | B- | node 746 (x=7, y=2) | 0.968 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 746 (x=7, y=2) | 0.0415 | <= 0.1 | ✅ | t50 CORE2D 38.5 d, PINN 40.1 d |
| node NRMSE | C+ | node 221 (x=2, y=2) | 0.00956 | <= 0.0506 | ✅ |  |
| node NSE | C+ | node 221 (x=2, y=2) | 0.94 | >= 0.95 | ❌ |  |
| t50 relative error | C+ | node 221 (x=2, y=2) | 0.466 | <= 0.1 | ❌ | t50 CORE2D 3.4 d, PINN 4.9 d |
| node NRMSE | C+ | node 431 (x=4, y=2) | 0.00616 | <= 0.0506 | ✅ |  |
| node NSE | C+ | node 431 (x=4, y=2) | 0.983 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 431 (x=4, y=2) | 0.139 | <= 0.1 | ❌ | t50 CORE2D 15.2 d, PINN 17.4 d |
| node NRMSE | C+ | node 746 (x=7, y=2) | 0.012 | <= 0.0506 | ✅ |  |
| node NSE | C+ | node 746 (x=7, y=2) | 0.958 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 746 (x=7, y=2) | 0.138 | <= 0.1 | ❌ | t50 CORE2D 40.1 d, PINN 45.6 d |
| node NRMSE | AB | node 221 (x=2, y=2) | 0.0143 | <= 0.1 | ✅ |  |
| node NSE | AB | node 221 (x=2, y=2) | 0.997 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 431 (x=4, y=2) | 0.0212 | <= 0.1 | ✅ |  |
| node NSE | AB | node 431 (x=4, y=2) | 0.991 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 746 (x=7, y=2) | 0.0442 | <= 0.1 | ✅ |  |
| node NSE | AB | node 746 (x=7, y=2) | 0.943 | >= 0.9 | ✅ |  |
| node NRMSE | CB | node 221 (x=2, y=2) | 0.0376 | <= 0.1 | ✅ |  |
| node NSE | CB | node 221 (x=2, y=2) | 0.962 | >= 0.9 | ✅ |  |
| node NRMSE | CB | node 431 (x=4, y=2) | 0.0116 | <= 0.1 | ✅ |  |
| node NSE | CB | node 431 (x=4, y=2) | 0.983 | >= 0.9 | ✅ |  |
| node NRMSE | CB | node 746 (x=7, y=2) | 0.00507 | <= 0.1 | ✅ |  |
| node NSE | CB | node 746 (x=7, y=2) | 0.971 | >= 0.9 | ✅ |  |
| field NRMSE | A+ | snapshots t > 0 | 0.0296 | <= 0.0507 | ✅ |  |
| field NRMSE (with t = 0, info) | A+ | all snapshots | 0.0297 |  | info |  |
| field NRMSE | B- | snapshots t > 0 | 0.0268 | <= 0.0508 | ✅ |  |
| field NRMSE (with t = 0, info) | B- | all snapshots | 0.027 |  | info |  |
| field NRMSE | C+ | snapshots t > 0 | 0.0251 | <= 0.0506 | ✅ |  |
| field NRMSE (with t = 0, info) | C+ | all snapshots | 0.0257 |  | info |  |
| field NRMSE | AB | snapshots t > 0, without the 21 inflow nodes | 0.0435 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | AB | snapshots t > 0 | 0.0588 |  | info |  |
| field NRMSE (with t = 0, info) | AB | all snapshots, without inflow nodes | 0.0432 |  | info |  |
| field NRMSE | CB | snapshots t > 0, without the 21 inflow nodes | 0.0302 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | CB | snapshots t > 0 | 0.0549 |  | info |  |
| field NRMSE (with t = 0, info) | CB | all snapshots, without inflow nodes | 0.03 |  | info |  |
| ∫ΔM relative error | AB | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.0977 | <= 0.1 | ✅ | ∫ΔM CORE2D 1.666, PINN 1.503 |
| ∫ΔM relative error (all nodes, info) | AB | t = 300 d | 0.0952 |  | info | ∫ΔM CORE2D 1.676, PINN 1.516 |
| ΔM sign agreement | AB | 54869 significant points | 0.999 | >= 1 | ❌ |  |
| ∫ΔM relative error | CB | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.0556 | <= 0.1 | ✅ | ∫ΔM CORE2D 1.203, PINN 1.27 |
| ∫ΔM relative error (all nodes, info) | CB | t = 300 d | 0.0718 |  | info | ∫ΔM CORE2D 1.221, PINN 1.308 |
| ΔM sign agreement | CB | 38551 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | snapshots t > 0 | 0.408 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0218, PINN RMSE 0.00889 |
| PINN RMSE / kinetic signal (with t = 0, info) | A+ | all snapshots | 0.412 |  | info | signal 0.0216, PINN RMSE 0.00891 |
| PINN RMSE / kinetic signal | B- | snapshots t > 0 | 0.371 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0217, PINN RMSE 0.00805 |
| PINN RMSE / kinetic signal (with t = 0, info) | B- | all snapshots | 0.376 |  | info | signal 0.0215, PINN RMSE 0.00809 |
| PINN RMSE / kinetic signal | C+ | snapshots t > 0 | 0.857 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.000877, PINN RMSE 0.000752 |
| PINN RMSE / kinetic signal (with t = 0, info) | C+ | all snapshots | 0.885 |  | info | signal 0.00087, PINN RMSE 0.00077 |

## Models scored

| case | checkpoint / status |
|---|---|
| K3-2D | ..\2Dcases\kin\Case3\models_K3_k1e-3_lt1r025s7_causal_then_plain_120k\phase2_model.pth |
