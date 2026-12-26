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
| K3-2D | 51 | 0 | **PASS** |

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
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.00191 | <= 0.0507 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.998 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 0.00697 | <= 0.1 | ✅ | t50 CORE2D 3.9 d, PINN 3.9 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.00039 | <= 0.0507 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.00469 | <= 0.1 | ✅ | t50 CORE2D 16.5 d, PINN 16.6 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.00126 | <= 0.0507 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.00368 | <= 0.1 | ✅ | t50 CORE2D 36.7 d, PINN 36.8 d |
| node NRMSE | B- | node 221 (x=2, y=2) | 0.00233 | <= 0.0508 | ✅ |  |
| node NSE | B- | node 221 (x=2, y=2) | 0.998 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 221 (x=2, y=2) | 0.0172 | <= 0.1 | ✅ | t50 CORE2D 4.2 d, PINN 4.1 d |
| node NRMSE | B- | node 431 (x=4, y=2) | 0.00105 | <= 0.0508 | ✅ |  |
| node NSE | B- | node 431 (x=4, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 431 (x=4, y=2) | 0.00934 | <= 0.1 | ✅ | t50 CORE2D 18.0 d, PINN 17.8 d |
| node NRMSE | B- | node 746 (x=7, y=2) | 0.00126 | <= 0.0508 | ✅ |  |
| node NSE | B- | node 746 (x=7, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 746 (x=7, y=2) | 0.00287 | <= 0.1 | ✅ | t50 CORE2D 38.5 d, PINN 38.4 d |
| node NRMSE | C+ | node 221 (x=2, y=2) | 0.0019 | <= 0.0506 | ✅ |  |
| node NSE | C+ | node 221 (x=2, y=2) | 0.998 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 221 (x=2, y=2) | 0.00294 | <= 0.1 | ✅ | t50 CORE2D 3.4 d, PINN 3.4 d |
| node NRMSE | C+ | node 431 (x=4, y=2) | 0.00163 | <= 0.0506 | ✅ |  |
| node NSE | C+ | node 431 (x=4, y=2) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 431 (x=4, y=2) | 0.041 | <= 0.1 | ✅ | t50 CORE2D 15.2 d, PINN 15.9 d |
| node NRMSE | C+ | node 746 (x=7, y=2) | 0.00208 | <= 0.0506 | ✅ |  |
| node NSE | C+ | node 746 (x=7, y=2) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 746 (x=7, y=2) | 0.0463 | <= 0.1 | ✅ | t50 CORE2D 40.1 d, PINN 38.2 d |
| node NRMSE | AB | node 221 (x=2, y=2) | 0.000875 | <= 0.1 | ✅ |  |
| node NSE | AB | node 221 (x=2, y=2) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 431 (x=4, y=2) | 0.00244 | <= 0.1 | ✅ |  |
| node NSE | AB | node 431 (x=4, y=2) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 746 (x=7, y=2) | 0.00657 | <= 0.1 | ✅ |  |
| node NSE | AB | node 746 (x=7, y=2) | 0.999 | >= 0.9 | ✅ |  |
| node NRMSE | CB | node 221 (x=2, y=2) | 0.00436 | <= 0.1 | ✅ |  |
| node NSE | CB | node 221 (x=2, y=2) | 0.999 | >= 0.9 | ✅ |  |
| node NRMSE | CB | node 431 (x=4, y=2) | 0.00744 | <= 0.1 | ✅ |  |
| node NSE | CB | node 431 (x=4, y=2) | 0.993 | >= 0.9 | ✅ |  |
| node NRMSE | CB | node 746 (x=7, y=2) | 0.00818 | <= 0.1 | ✅ |  |
| node NSE | CB | node 746 (x=7, y=2) | 0.924 | >= 0.9 | ✅ |  |
| field NRMSE | A+ | snapshots t > 0 | 0.00411 | <= 0.0507 | ✅ |  |
| field NRMSE (with t = 0, info) | A+ | all snapshots | 0.0111 |  | info |  |
| field NRMSE | B- | snapshots t > 0 | 0.0041 | <= 0.0508 | ✅ |  |
| field NRMSE (with t = 0, info) | B- | all snapshots | 0.0111 |  | info |  |
| field NRMSE | C+ | snapshots t > 0 | 0.00507 | <= 0.0506 | ✅ |  |
| field NRMSE (with t = 0, info) | C+ | all snapshots | 0.0116 |  | info |  |
| field NRMSE | AB | snapshots t > 0, without the 21 inflow nodes | 0.00697 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | AB | snapshots t > 0 | 0.0103 |  | info |  |
| field NRMSE (with t = 0, info) | AB | all snapshots, without inflow nodes | 0.00692 |  | info |  |
| field NRMSE | CB | snapshots t > 0, without the 21 inflow nodes | 0.0118 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | CB | snapshots t > 0 | 0.0147 |  | info |  |
| field NRMSE (with t = 0, info) | CB | all snapshots, without inflow nodes | 0.0117 |  | info |  |
| ∫ΔM relative error | AB | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.0122 | <= 0.1 | ✅ | ∫ΔM CORE2D 1.666, PINN 1.686 |
| ∫ΔM relative error (all nodes, info) | AB | t = 300 d | 0.013 |  | info | ∫ΔM CORE2D 1.676, PINN 1.698 |
| ΔM sign agreement | AB | 54869 significant points | 1 | >= 1 | ✅ |  |
| ∫ΔM relative error | CB | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.0418 | <= 0.1 | ✅ | ∫ΔM CORE2D 1.203, PINN 1.254 |
| ∫ΔM relative error (all nodes, info) | CB | t = 300 d | 0.0444 |  | info | ∫ΔM CORE2D 1.221, PINN 1.275 |
| ΔM sign agreement | CB | 38551 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | snapshots t > 0 | 0.0566 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0218, PINN RMSE 0.00123 |
| PINN RMSE / kinetic signal (with t = 0, info) | A+ | all snapshots | 0.154 |  | info | signal 0.0216, PINN RMSE 0.00333 |
| PINN RMSE / kinetic signal | B- | snapshots t > 0 | 0.0568 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0217, PINN RMSE 0.00123 |
| PINN RMSE / kinetic signal (with t = 0, info) | B- | all snapshots | 0.155 |  | info | signal 0.0215, PINN RMSE 0.00333 |
| PINN RMSE / kinetic signal | C+ | snapshots t > 0 | 0.173 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.000877, PINN RMSE 0.000152 |
| PINN RMSE / kinetic signal (with t = 0, info) | C+ | all snapshots | 0.399 |  | info | signal 0.00087, PINN RMSE 0.000347 |

## Models scored

| case | checkpoint / status |
|---|---|
| K3-2D | ..\2Dcases\kin\Case3\models_K3_k1e-3_ebties7_causal_then_plain_120k\phase2_model.pth |
