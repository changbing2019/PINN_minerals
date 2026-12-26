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
| K1-2D-Da1 | 31 | 0 | **PASS** |

## K1-2D-Da1

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-2_disc_t | 0.000135 |  | info | 2 x difference from base run on 64260 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-2_disc_t | 0.00011 |  | info | 2 x difference from base run on 64260 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-2_disc_t | 5.14e-05 |  | info | 2 x difference from base run on 64260 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-2_disc_x | 0.00101 |  | info | 1 x difference from base run on 32760 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-2_disc_x | 0.00101 |  | info | 1 x difference from base run on 32760 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-2_disc_x | 0.00093 |  | info | 1 x difference from base run on 32760 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-2_disc_y | 0.0158 |  | info | 1 x difference from base run on 33660 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-2_disc_y | 0.0158 |  | info | 1 x difference from base run on 33660 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-2_disc_y | 0.00654 |  | info | 1 x difference from base run on 33660 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | sum = estimate | 0.0169 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | B- | sum = estimate | 0.0169 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | AB | sum = estimate | 0.00753 |  | info | thresholds relaxed to 3x this where larger |
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.00213 | <= 0.0508 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 0.00921 | <= 0.1 | ✅ | t50 CORE2D 4.4 d, PINN 4.4 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.00049 | <= 0.0508 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.00411 | <= 0.1 | ✅ | t50 CORE2D 18.2 d, PINN 18.1 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.000379 | <= 0.0508 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.00313 | <= 0.1 | ✅ | t50 CORE2D 37.4 d, PINN 37.2 d |
| node NRMSE | B- | node 221 (x=2, y=2) | 0.00197 | <= 0.0507 | ✅ |  |
| node NSE | B- | node 221 (x=2, y=2) | 0.998 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 221 (x=2, y=2) | 0.0157 | <= 0.1 | ✅ | t50 CORE2D 3.6 d, PINN 3.6 d |
| node NRMSE | B- | node 431 (x=4, y=2) | 0.000344 | <= 0.0507 | ✅ |  |
| node NSE | B- | node 431 (x=4, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 431 (x=4, y=2) | 0.00163 | <= 0.1 | ✅ | t50 CORE2D 15.8 d, PINN 15.8 d |
| node NRMSE | B- | node 746 (x=7, y=2) | 0.00042 | <= 0.0507 | ✅ |  |
| node NSE | B- | node 746 (x=7, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 746 (x=7, y=2) | 0.00226 | <= 0.1 | ✅ | t50 CORE2D 38.4 d, PINN 38.5 d |
| node NRMSE | AB | node 221 (x=2, y=2) | 0.000226 | <= 0.1 | ✅ |  |
| node NSE | AB | node 221 (x=2, y=2) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 431 (x=4, y=2) | 0.000284 | <= 0.1 | ✅ |  |
| node NSE | AB | node 431 (x=4, y=2) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 746 (x=7, y=2) | 0.000888 | <= 0.1 | ✅ |  |
| node NSE | AB | node 746 (x=7, y=2) | 1 | >= 0.9 | ✅ |  |
| field NRMSE | A+ | snapshots t > 0 | 0.00397 | <= 0.0508 | ✅ |  |
| field NRMSE (with t = 0, info) | A+ | all snapshots | 0.011 |  | info |  |
| field NRMSE | B- | snapshots t > 0 | 0.00397 | <= 0.0507 | ✅ |  |
| field NRMSE (with t = 0, info) | B- | all snapshots | 0.0111 |  | info |  |
| field NRMSE | AB | snapshots t > 0, without the 21 inflow nodes | 0.00469 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | AB | snapshots t > 0 | 0.00873 |  | info |  |
| field NRMSE (with t = 0, info) | AB | all snapshots, without inflow nodes | 0.00465 |  | info |  |
| ∫ΔM relative error | AB | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.00587 | <= 0.1 | ✅ | ∫ΔM CORE2D 7.317, PINN 7.36 |
| ∫ΔM relative error (all nodes, info) | AB | t = 300 d | 0.00805 |  | info | ∫ΔM CORE2D 7.405, PINN 7.464 |
| ΔM sign agreement | AB | 47781 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | snapshots t > 0 | 0.107 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0112, PINN RMSE 0.00119 |
| PINN RMSE / kinetic signal (with t = 0, info) | A+ | all snapshots | 0.299 |  | info | signal 0.0111, PINN RMSE 0.00331 |
| PINN RMSE / kinetic signal | B- | snapshots t > 0 | 0.107 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0112, PINN RMSE 0.00119 |
| PINN RMSE / kinetic signal (with t = 0, info) | B- | all snapshots | 0.3 |  | info | signal 0.0111, PINN RMSE 0.00332 |

## Models scored

| case | checkpoint / status |
|---|---|
| K1-2D-Da1 | ..\2Dcases\kin\Case1\models_K1_k1e-2_ebties13_causal_then_plain_120k\phase2_model.pth |
