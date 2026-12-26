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
| K3-1D | 50 | 0 | **PASS** |

## K3-1D

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| CORE2D discretization NRMSE (info) | A+ | K3_k1e-3_disc_t | 0.000453 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K3_k1e-3_disc_t | 0.000503 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | C+ | K3_k1e-3_disc_t | 0.000466 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K3_k1e-3_disc_t | 0.000295 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | CB | K3_k1e-3_disc_t | 0.000136 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K3_k1e-3_disc_x | 0.000336 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K3_k1e-3_disc_x | 0.000406 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | C+ | K3_k1e-3_disc_x | 0.00028 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K3_k1e-3_disc_x | 0.000225 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | CB | K3_k1e-3_disc_x | 0.000557 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | sum = estimate | 0.000789 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | B- | sum = estimate | 0.000909 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | C+ | sum = estimate | 0.000747 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | AB | sum = estimate | 0.00052 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | CB | sum = estimate | 0.000693 |  | info | thresholds relaxed to 3x this where larger |
| node NRMSE | A+ | node 21 (x=2) | 0.00371 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 21 (x=2) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 21 (x=2) | 0.0257 | <= 0.1 | ✅ | t50 CORE2D 15.1 d, PINN 15.5 d |
| node NRMSE | A+ | node 42 (x=4) | 0.00318 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 42 (x=4) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 42 (x=4) | 0.0179 | <= 0.1 | ✅ | t50 CORE2D 35.0 d, PINN 35.6 d |
| node NRMSE | A+ | node 71 (x=7) | 0.00437 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 71 (x=7) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 71 (x=7) | 0.0111 | <= 0.1 | ✅ | t50 CORE2D 63.9 d, PINN 64.6 d |
| node NRMSE | B- | node 21 (x=2) | 0.00796 | <= 0.05 | ✅ |  |
| node NSE | B- | node 21 (x=2) | 0.997 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 21 (x=2) | 0.0668 | <= 0.1 | ✅ | t50 CORE2D 10.1 d, PINN 10.7 d |
| node NRMSE | B- | node 42 (x=4) | 0.00713 | <= 0.05 | ✅ |  |
| node NSE | B- | node 42 (x=4) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 42 (x=4) | 0.0299 | <= 0.1 | ✅ | t50 CORE2D 22.3 d, PINN 22.9 d |
| node NRMSE | B- | node 71 (x=7) | 0.00652 | <= 0.05 | ✅ |  |
| node NSE | B- | node 71 (x=7) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 71 (x=7) | 0.0176 | <= 0.1 | ✅ | t50 CORE2D 43.0 d, PINN 43.8 d |
| node NRMSE | C+ | node 21 (x=2) | 0.00469 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 21 (x=2) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 21 (x=2) | 0.0226 | <= 0.1 | ✅ | t50 CORE2D 16.6 d, PINN 17.0 d |
| node NRMSE | C+ | node 42 (x=4) | 0.00328 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 42 (x=4) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 42 (x=4) | 0.00818 | <= 0.1 | ✅ | t50 CORE2D 40.8 d, PINN 41.2 d |
| node NRMSE | C+ | node 71 (x=7) | 0.0045 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 71 (x=7) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 71 (x=7) | 0.008 | <= 0.1 | ✅ | t50 CORE2D 75.8 d, PINN 76.4 d |
| node NRMSE | AB | node 21 (x=2) | 0.00131 | <= 0.1 | ✅ |  |
| node NSE | AB | node 21 (x=2) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 42 (x=4) | 0.00406 | <= 0.1 | ✅ |  |
| node NSE | AB | node 42 (x=4) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 71 (x=7) | 0.00189 | <= 0.1 | ✅ |  |
| node NSE | AB | node 71 (x=7) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | CB | node 21 (x=2) | 0.0017 | <= 0.1 | ✅ |  |
| node NSE | CB | node 21 (x=2) | 0.999 | >= 0.9 | ✅ |  |
| node NRMSE | CB | node 42 (x=4) | 0.000765 | <= 0.1 | ✅ |  |
| node NSE | CB | node 42 (x=4) | 0.999 | >= 0.9 | ✅ |  |
| node NRMSE | CB | node 71 (x=7) | 0.000427 | <= 0.1 | ✅ |  |
| field NRMSE | A+ | all snapshots | 0.0115 | <= 0.05 | ✅ |  |
| field NRMSE | B- | all snapshots | 0.0134 | <= 0.05 | ✅ |  |
| field NRMSE | C+ | all snapshots | 0.0138 | <= 0.05 | ✅ |  |
| field NRMSE | AB | all snapshots | 0.0657 | <= 0.1 | ✅ |  |
| field NRMSE | CB | all snapshots | 0.0989 | <= 0.1 | ✅ |  |
| ∫ΔM relative error | AB | t = 300 d | 0.00298 | <= 0.1 | ✅ | ∫ΔM CORE2D -2.399, PINN -2.406 |
| ΔM sign agreement | AB | 2553 significant points | 1 | >= 1 | ✅ |  |
| ∫ΔM relative error | CB | t = 300 d | 0.0666 | <= 0.1 | ✅ | ∫ΔM CORE2D 8.321, PINN 8.875 |
| ΔM sign agreement | CB | 1992 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | all snapshots | 0.00297 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.712, PINN RMSE 0.00212 |
| PINN RMSE / kinetic signal | B- | all snapshots | 0.107 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0605, PINN RMSE 0.00646 |
| PINN RMSE / kinetic signal | C+ | all snapshots | 0.0206 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.657, PINN RMSE 0.0135 |

## Models scored

| case | checkpoint / status |
|---|---|
| K3-1D | mineralreaction_kin\models_K3_k1e-3_causal_then_plain_120k\model_final.pt |
