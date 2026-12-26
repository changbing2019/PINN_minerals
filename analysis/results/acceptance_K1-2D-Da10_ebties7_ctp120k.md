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
| K1-2D-Da10 | 29 | 0 | **PASS** |

## K1-2D-Da10

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-1_disc_t | 0.000153 |  | info | 2 x difference from base run on 64260 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-1_disc_t | 9.08e-05 |  | info | 2 x difference from base run on 64260 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-1_disc_t | 3.49e-05 |  | info | 2 x difference from base run on 64260 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-1_disc_x | 0.00102 |  | info | 1 x difference from base run on 32760 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-1_disc_x | 0.001 |  | info | 1 x difference from base run on 32760 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-1_disc_x | 0.00133 |  | info | 1 x difference from base run on 32760 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-1_disc_y | 0.0158 |  | info | 1 x difference from base run on 33660 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-1_disc_y | 0.0158 |  | info | 1 x difference from base run on 33660 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-1_disc_y | 0.00804 |  | info | 1 x difference from base run on 33660 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | sum = estimate | 0.017 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | B- | sum = estimate | 0.0169 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | AB | sum = estimate | 0.0094 |  | info | thresholds relaxed to 3x this where larger |
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.00216 | <= 0.0509 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 0.00373 | <= 0.1 | ✅ | t50 CORE2D 4.0 d, PINN 4.0 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.000437 | <= 0.0509 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.00127 | <= 0.1 | ✅ | t50 CORE2D 16.0 d, PINN 16.0 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.000148 | <= 0.0509 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.00167 | <= 0.1 | ✅ | t50 CORE2D 35.6 d, PINN 35.6 d |
| node NRMSE | B- | node 221 (x=2, y=2) | 0.00198 | <= 0.0506 | ✅ |  |
| node NSE | B- | node 221 (x=2, y=2) | 0.998 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 221 (x=2, y=2) | 0.0189 | <= 0.1 | ✅ | t50 CORE2D 4.0 d, PINN 4.0 d |
| node NRMSE | B- | node 431 (x=4, y=2) | 0.000314 | <= 0.0506 | ✅ |  |
| node NSE | B- | node 431 (x=4, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 431 (x=4, y=2) | 0.00342 | <= 0.1 | ✅ | t50 CORE2D 19.5 d, PINN 19.6 d |
| node NRMSE | B- | node 746 (x=7, y=2) | 0.000126 | <= 0.0506 | ✅ |  |
| node NSE | B- | node 746 (x=7, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 746 (x=7, y=2) | 0.0002 | <= 0.1 | ✅ | t50 CORE2D 41.9 d, PINN 41.8 d |
| node NRMSE | AB | node 221 (x=2, y=2) | 0.000509 | <= 0.1 | ✅ |  |
| node NSE | AB | node 221 (x=2, y=2) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 431 (x=4, y=2) | 0.000592 | <= 0.1 | ✅ |  |
| node NRMSE | AB | node 746 (x=7, y=2) | 0.000215 | <= 0.1 | ✅ |  |
| field NRMSE | A+ | snapshots t > 0 | 0.00397 | <= 0.0509 | ✅ |  |
| field NRMSE (with t = 0, info) | A+ | all snapshots | 0.0109 |  | info |  |
| field NRMSE | B- | snapshots t > 0 | 0.00398 | <= 0.0506 | ✅ |  |
| field NRMSE (with t = 0, info) | B- | all snapshots | 0.0112 |  | info |  |
| field NRMSE | AB | snapshots t > 0, without the 21 inflow nodes | 0.00685 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | AB | snapshots t > 0 | 0.0166 |  | info |  |
| field NRMSE (with t = 0, info) | AB | all snapshots, without inflow nodes | 0.00679 |  | info |  |
| ∫ΔM relative error | AB | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.0376 | <= 0.1 | ✅ | ∫ΔM CORE2D 15.54, PINN 16.13 |
| ∫ΔM relative error (all nodes, info) | AB | t = 300 d | 0.0512 |  | info | ∫ΔM CORE2D 16.19, PINN 17.02 |
| ΔM sign agreement | AB | 13664 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | snapshots t > 0 | 0.281 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.00423, PINN RMSE 0.00119 |
| PINN RMSE / kinetic signal (with t = 0, info) | A+ | all snapshots | 0.78 |  | info | signal 0.00419, PINN RMSE 0.00327 |
| PINN RMSE / kinetic signal | B- | snapshots t > 0 | 0.282 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.00423, PINN RMSE 0.00119 |
| PINN RMSE / kinetic signal (with t = 0, info) | B- | all snapshots | 0.802 |  | info | signal 0.00419, PINN RMSE 0.00336 |

## Models scored

| case | checkpoint / status |
|---|---|
| K1-2D-Da10 | ..\2Dcases\kin\Case1\models_K1_k1e-1_ebties7_causal_then_plain_120k\phase2_model.pth |
