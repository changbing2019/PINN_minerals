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
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.0107 | <= 0.0507 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.952 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 0.0995 | <= 0.1 | ✅ | t50 CORE2D 3.9 d, PINN 4.3 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.0203 | <= 0.0507 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 0.907 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.0463 | <= 0.1 | ✅ | t50 CORE2D 16.5 d, PINN 15.7 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.0304 | <= 0.0507 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 0.875 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.0243 | <= 0.1 | ✅ | t50 CORE2D 36.7 d, PINN 35.8 d |
| node NRMSE | B- | node 221 (x=2, y=2) | 0.00644 | <= 0.0508 | ✅ |  |
| node NSE | B- | node 221 (x=2, y=2) | 0.985 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 221 (x=2, y=2) | 0.143 | <= 0.1 | ❌ | t50 CORE2D 4.2 d, PINN 4.8 d |
| node NRMSE | B- | node 431 (x=4, y=2) | 0.0125 | <= 0.0508 | ✅ |  |
| node NSE | B- | node 431 (x=4, y=2) | 0.974 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 431 (x=4, y=2) | 0.00764 | <= 0.1 | ✅ | t50 CORE2D 18.0 d, PINN 18.1 d |
| node NRMSE | B- | node 746 (x=7, y=2) | 0.0203 | <= 0.0508 | ✅ |  |
| node NSE | B- | node 746 (x=7, y=2) | 0.962 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 746 (x=7, y=2) | 0.0306 | <= 0.1 | ✅ | t50 CORE2D 38.5 d, PINN 37.3 d |
| node NRMSE | C+ | node 221 (x=2, y=2) | 0.0109 | <= 0.0506 | ✅ |  |
| node NSE | C+ | node 221 (x=2, y=2) | 0.923 | >= 0.95 | ❌ |  |
| t50 relative error | C+ | node 221 (x=2, y=2) | 0.412 | <= 0.1 | ❌ | t50 CORE2D 3.4 d, PINN 4.8 d |
| node NRMSE | C+ | node 431 (x=4, y=2) | 0.00856 | <= 0.0506 | ✅ |  |
| node NSE | C+ | node 431 (x=4, y=2) | 0.968 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 431 (x=4, y=2) | 0.32 | <= 0.1 | ❌ | t50 CORE2D 15.2 d, PINN 20.1 d |
| node NRMSE | C+ | node 746 (x=7, y=2) | 0.0138 | <= 0.0506 | ✅ |  |
| node NSE | C+ | node 746 (x=7, y=2) | 0.945 | >= 0.95 | ❌ |  |
| t50 relative error | C+ | node 746 (x=7, y=2) | 0.112 | <= 0.1 | ❌ | t50 CORE2D 40.1 d, PINN 44.5 d |
| node NRMSE | AB | node 221 (x=2, y=2) | 0.0153 | <= 0.1 | ✅ |  |
| node NSE | AB | node 221 (x=2, y=2) | 0.997 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 431 (x=4, y=2) | 0.0314 | <= 0.1 | ✅ |  |
| node NSE | AB | node 431 (x=4, y=2) | 0.979 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 746 (x=7, y=2) | 0.0529 | <= 0.1 | ✅ |  |
| node NSE | AB | node 746 (x=7, y=2) | 0.918 | >= 0.9 | ✅ |  |
| node NRMSE | CB | node 221 (x=2, y=2) | 0.0264 | <= 0.1 | ✅ |  |
| node NSE | CB | node 221 (x=2, y=2) | 0.981 | >= 0.9 | ✅ |  |
| node NRMSE | CB | node 431 (x=4, y=2) | 0.00575 | <= 0.1 | ✅ |  |
| node NSE | CB | node 431 (x=4, y=2) | 0.996 | >= 0.9 | ✅ |  |
| node NRMSE | CB | node 746 (x=7, y=2) | 0.00504 | <= 0.1 | ✅ |  |
| node NSE | CB | node 746 (x=7, y=2) | 0.971 | >= 0.9 | ✅ |  |
| field NRMSE | A+ | snapshots t > 0 | 0.0333 | <= 0.0507 | ✅ |  |
| field NRMSE (with t = 0, info) | A+ | all snapshots | 0.0333 |  | info |  |
| field NRMSE | B- | snapshots t > 0 | 0.0276 | <= 0.0508 | ✅ |  |
| field NRMSE (with t = 0, info) | B- | all snapshots | 0.0278 |  | info |  |
| field NRMSE | C+ | snapshots t > 0 | 0.0259 | <= 0.0506 | ✅ |  |
| field NRMSE (with t = 0, info) | C+ | all snapshots | 0.0263 |  | info |  |
| field NRMSE | AB | snapshots t > 0, without the 21 inflow nodes | 0.0514 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | AB | snapshots t > 0 | 0.0638 |  | info |  |
| field NRMSE (with t = 0, info) | AB | all snapshots, without inflow nodes | 0.051 |  | info |  |
| field NRMSE | CB | snapshots t > 0, without the 21 inflow nodes | 0.0259 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | CB | snapshots t > 0 | 0.0493 |  | info |  |
| field NRMSE (with t = 0, info) | CB | all snapshots, without inflow nodes | 0.0257 |  | info |  |
| ∫ΔM relative error | AB | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.118 | <= 0.1 | ❌ | ∫ΔM CORE2D 1.666, PINN 1.47 |
| ∫ΔM relative error (all nodes, info) | AB | t = 300 d | 0.116 |  | info | ∫ΔM CORE2D 1.676, PINN 1.481 |
| ΔM sign agreement | AB | 54869 significant points | 0.999 | >= 1 | ❌ |  |
| ∫ΔM relative error | CB | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.0162 | <= 0.1 | ✅ | ∫ΔM CORE2D 1.203, PINN 1.223 |
| ∫ΔM relative error (all nodes, info) | CB | t = 300 d | 0.0278 |  | info | ∫ΔM CORE2D 1.221, PINN 1.254 |
| ΔM sign agreement | CB | 38551 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | snapshots t > 0 | 0.459 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0218, PINN RMSE 0.00999 |
| PINN RMSE / kinetic signal (with t = 0, info) | A+ | all snapshots | 0.463 |  | info | signal 0.0216, PINN RMSE 0.01 |
| PINN RMSE / kinetic signal | B- | snapshots t > 0 | 0.382 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0217, PINN RMSE 0.00829 |
| PINN RMSE / kinetic signal (with t = 0, info) | B- | all snapshots | 0.387 |  | info | signal 0.0215, PINN RMSE 0.00833 |
| PINN RMSE / kinetic signal | C+ | snapshots t > 0 | 0.886 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.000877, PINN RMSE 0.000778 |
| PINN RMSE / kinetic signal (with t = 0, info) | C+ | all snapshots | 0.906 |  | info | signal 0.00087, PINN RMSE 0.000788 |

## Models scored

| case | checkpoint / status |
|---|---|
| K3-2D | ..\2Dcases\kin\Case3\models_K3_k1e-3_lt1r025_causal_then_plain_120k\phase2_model.pth |
