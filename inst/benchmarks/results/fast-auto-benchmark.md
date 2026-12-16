# fast="auto" vs fast=FALSE on closed-form FOCEi-family fits

18 fits; 15 resolved to fast=TRUE; both settings fit 18.  Median speedup (bobyqa time / auto time) 1.41x; median |dObjf| 0.0001; auto worse by > 0.1 on 0.

| source | est | bobyqa (s) | outer | auto (s) | outer | auto fast/outerOpt | dObjf |
|---|---|---|---|---|---|---|---|
| pk-1cmt-oral-closed-form | focei | 0.301 | 46 | 0.153 | 5 | TRUE/trust | -0.0031 |
| emax | focei | 0.242 | 53 | 0.089 | 5 | TRUE/trust | -0.0003 |
| pk-1cmt-oral-closed-form | foce | 0.324 | 78 | 0.254 | 34 | TRUE/nlminb | -0.0027 |
| emax | foce | 0.157 | 53 | 0.116 | 27 | TRUE/nlminb | 0.0004 |
| test:focei-fast-auto#1 | focei | 0.046 | 61 | 0.031 | 6 | TRUE/trust | -0.0010 |
| test:focei-final-best-eta#1 | focei | 0.103 | 194 | 0.052 | 18 | TRUE/trust | -0.0000 |
| test:focei-final-best-eta#2 | focei | 0.130 | 194 | 0.028 | 18 | TRUE/trust | -0.0000 |
| test:focei-final-best-eta#3 | focei | 0.108 | 194 | 0.027 | 18 | TRUE/trust | -0.0000 |
| test:focei-norm-scale-1114#1 | focei | 0.228 | 299 | 0.027 | 8 | TRUE/trust | -0.0019 |
| test:focei-norm-scale-1114#2 | focei | 0.093 | 80 | 0.017 | 9 | TRUE/trust | -5.9390 |
| test:focei-norm-scale-1114#3 | focei | 0.338 | 542 | 0.824 | 297 | TRUE/trust | -0.0001 |
| test:focei-norm-scale-1114#4 | focei | 0.255 | 407 | 0.882 | 292 | TRUE/trust | -0.0000 |
| test:focei-norm-scale-1114#5 | focei | 0.191 | 407 | 0.920 | 292 | TRUE/trust | -0.0000 |
| test:focei-scale-adapt-1320#1 | focei | 0.264 | 327 | 0.240 | 327 | FALSE/bobyqa | 0.0000 |
| test:focei-scale-linear-1320#1 | focei | 0.156 | 195 | 0.151 | 195 | FALSE/bobyqa | 0.0000 |
| test:omega-collapse-warn#1 | focei | 0.843 | 349 | 0.290 | 18 | TRUE/trust | -0.0000 |
| test:strcmp-literal-order#1 | focei | 0.119 | 422 | 0.102 | 35 | TRUE/trust | -0.0002 |
| test:strcmp-literal-order#2 | focei | 0.014 | 155 | 0.010 | 155 | FALSE/bobyqa | 0.0000 |
