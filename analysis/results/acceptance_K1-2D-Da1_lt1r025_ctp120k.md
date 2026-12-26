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
| K1-2D-Da1 | 31 | 5 | **FAIL** |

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
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.0086 | <= 0.0508 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.978 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 0.179 | <= 0.1 | ❌ | t50 CORE2D 4.4 d, PINN 5.2 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.0149 | <= 0.0508 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 0.969 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.0401 | <= 0.1 | ✅ | t50 CORE2D 18.2 d, PINN 17.5 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.0239 | <= 0.0508 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 0.958 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.0741 | <= 0.1 | ✅ | t50 CORE2D 37.4 d, PINN 34.6 d |
| node NRMSE | B- | node 221 (x=2, y=2) | 0.00564 | <= 0.0507 | ✅ |  |
| node NSE | B- | node 221 (x=2, y=2) | 0.983 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 221 (x=2, y=2) | 0.125 | <= 0.1 | ❌ | t50 CORE2D 3.6 d, PINN 4.1 d |
| node NRMSE | B- | node 431 (x=4, y=2) | 0.00959 | <= 0.0507 | ✅ |  |
| node NSE | B- | node 431 (x=4, y=2) | 0.971 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 431 (x=4, y=2) | 0.081 | <= 0.1 | ✅ | t50 CORE2D 15.8 d, PINN 14.5 d |
| node NRMSE | B- | node 746 (x=7, y=2) | 0.0159 | <= 0.0507 | ✅ |  |
| node NSE | B- | node 746 (x=7, y=2) | 0.949 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 746 (x=7, y=2) | 0.0804 | <= 0.1 | ✅ | t50 CORE2D 38.4 d, PINN 35.3 d |
| node NRMSE | AB | node 221 (x=2, y=2) | 0.0122 | <= 0.1 | ✅ |  |
| node NSE | AB | node 221 (x=2, y=2) | 0.996 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 431 (x=4, y=2) | 0.00958 | <= 0.1 | ✅ |  |
| node NSE | AB | node 431 (x=4, y=2) | 0.992 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 746 (x=7, y=2) | 0.00539 | <= 0.1 | ✅ |  |
| node NSE | AB | node 746 (x=7, y=2) | 0.988 | >= 0.9 | ✅ |  |
| field NRMSE | A+ | snapshots t > 0 | 0.0284 | <= 0.0508 | ✅ |  |
| field NRMSE (with t = 0, info) | A+ | all snapshots | 0.0284 |  | info |  |
| field NRMSE | B- | snapshots t > 0 | 0.0227 | <= 0.0507 | ✅ |  |
| field NRMSE (with t = 0, info) | B- | all snapshots | 0.0228 |  | info |  |
| field NRMSE | AB | snapshots t > 0, without the 21 inflow nodes | 0.0192 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | AB | snapshots t > 0 | 0.0443 |  | info |  |
| field NRMSE (with t = 0, info) | AB | all snapshots, without inflow nodes | 0.019 |  | info |  |
| ∫ΔM relative error | AB | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.0302 | <= 0.1 | ✅ | ∫ΔM CORE2D 7.317, PINN 7.538 |
| ∫ΔM relative error (all nodes, info) | AB | t = 300 d | 0.0375 |  | info | ∫ΔM CORE2D 7.405, PINN 7.682 |
| ΔM sign agreement | AB | 47781 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | snapshots t > 0 | 0.764 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0112, PINN RMSE 0.00853 |
| PINN RMSE / kinetic signal (with t = 0, info) | A+ | all snapshots | 0.768 |  | info | signal 0.0111, PINN RMSE 0.00851 |
| PINN RMSE / kinetic signal | B- | snapshots t > 0 | 0.61 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0112, PINN RMSE 0.00681 |
| PINN RMSE / kinetic signal (with t = 0, info) | B- | all snapshots | 0.618 |  | info | signal 0.0111, PINN RMSE 0.00684 |

## Models scored

| case | checkpoint / status |
|---|---|
| K1-2D-Da1 | ..\2Dcases\kin\Case1\models_K1_k1e-2_lt1r025_causal_then_plain_120k\phase2_model.pth |
