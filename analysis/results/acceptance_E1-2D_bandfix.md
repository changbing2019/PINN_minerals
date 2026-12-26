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
| E1-2D | 20 | 15 | **FAIL** |

## E1-2D

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| node NRMSE | A+ | node 211 (x=2, y=0) | 0.043 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 211 (x=2, y=0) | 0.35 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 211 (x=2, y=0) | 0.216 | <= 0.1 | ❌ | t50 CORE2D 9.3 d, PINN 7.3 d |
| node NRMSE | A+ | node 421 (x=4, y=0) | 0.0511 | <= 0.05 | ❌ |  |
| node NSE | A+ | node 421 (x=4, y=0) | 0.656 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 421 (x=4, y=0) | 0.303 | <= 0.1 | ❌ | t50 CORE2D 18.3 d, PINN 12.7 d |
| node NRMSE | A+ | node 741 (x=7, y=1) | 0.0517 | <= 0.05 | ❌ |  |
| node NSE | A+ | node 741 (x=7, y=1) | 0.809 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 741 (x=7, y=1) | 0.196 | <= 0.1 | ❌ | t50 CORE2D 35.7 d, PINN 28.7 d |
| node NRMSE | B- | node 211 (x=2, y=0) | 0.0263 | <= 0.05 | ✅ |  |
| node NSE | B- | node 211 (x=2, y=0) | 0.17 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 211 (x=2, y=0) | 0.265 | <= 0.1 | ❌ | t50 CORE2D 11.1 d, PINN 8.2 d |
| node NRMSE | B- | node 421 (x=4, y=0) | 0.0352 | <= 0.05 | ✅ |  |
| node NSE | B- | node 421 (x=4, y=0) | 0.517 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 421 (x=4, y=0) | 0.346 | <= 0.1 | ❌ | t50 CORE2D 22.8 d, PINN 14.9 d |
| node NRMSE | B- | node 741 (x=7, y=1) | 0.0362 | <= 0.05 | ✅ |  |
| node NSE | B- | node 741 (x=7, y=1) | 0.72 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 741 (x=7, y=1) | 0.198 | <= 0.1 | ❌ | t50 CORE2D 42.1 d, PINN 33.8 d |
| field NRMSE | A+ | all snapshots | 0.0502 | <= 0.05 | ❌ |  |
| field NRMSE | B- | all snapshots | 0.0404 | <= 0.05 | ✅ |  |
