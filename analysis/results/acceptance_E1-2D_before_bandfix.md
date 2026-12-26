# 2-D equilibrium PINN acceptance against CORE2D (solutes)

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
| E1-2D | 20 | 11 | **FAIL** |

## E1-2D

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| node NRMSE | A+ | node 211 (x=2, y=0) | 0.0284 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 211 (x=2, y=0) | 0.717 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 211 (x=2, y=0) | 0.083 | <= 0.1 | ✅ | t50 CORE2D 9.3 d, PINN 8.5 d |
| node NRMSE | A+ | node 421 (x=4, y=0) | 0.0365 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 421 (x=4, y=0) | 0.824 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 421 (x=4, y=0) | 0.0376 | <= 0.1 | ✅ | t50 CORE2D 18.3 d, PINN 17.6 d |
| node NRMSE | A+ | node 741 (x=7, y=1) | 0.0469 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 741 (x=7, y=1) | 0.843 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 741 (x=7, y=1) | 0.434 | <= 0.1 | ❌ | t50 CORE2D 35.7 d, PINN 20.2 d |
| node NRMSE | B- | node 211 (x=2, y=0) | 0.0171 | <= 0.05 | ✅ |  |
| node NSE | B- | node 211 (x=2, y=0) | 0.65 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 211 (x=2, y=0) | 0.191 | <= 0.1 | ❌ | t50 CORE2D 11.1 d, PINN 9.0 d |
| node NRMSE | B- | node 421 (x=4, y=0) | 0.0248 | <= 0.05 | ✅ |  |
| node NSE | B- | node 421 (x=4, y=0) | 0.76 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 421 (x=4, y=0) | 0.156 | <= 0.1 | ❌ | t50 CORE2D 22.8 d, PINN 19.2 d |
| node NRMSE | B- | node 741 (x=7, y=1) | 0.0317 | <= 0.05 | ✅ |  |
| node NSE | B- | node 741 (x=7, y=1) | 0.786 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 741 (x=7, y=1) | 0.474 | <= 0.1 | ❌ | t50 CORE2D 42.1 d, PINN 22.1 d |
| field NRMSE | A+ | all snapshots | 0.0544 | <= 0.05 | ❌ |  |
| field NRMSE | B- | all snapshots | 0.0429 | <= 0.05 | ✅ |  |
