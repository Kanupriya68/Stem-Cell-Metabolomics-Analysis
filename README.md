## Data description

**LCMS .led data files** :
* 04APR2022 Run 1 
* 05APR2022 Run 2 
* 12APR2022 Run 6 
* 13APR2022 Run 7

**Description**
* Same X5 diluted samples used for all 4 runs
* X5 metabolite method used for run 1 and 2 | X10 metabolite method used for run 6 and 7
* Metabolites not detected during optimisation (highlighted red in .xlx) were kept in methods regardless

**Sample name list overview**

**cell and viability counts**

Experiments were done in technical triplicates per run:

so there are 3 counts per Run/differentiation/cell line/time-point


**Notes**

In Run7 'X5 MESO R5 RCiB10 D1 new_Worklist CiRA Run 7_13042022_089.mzML' is removed from dataset as it throws error during analysis


**General Debugging**

lcms web app -> view chromatogram -> plots do not show -> instantiate 'WindowsPath' on your system

**Dataset**
```
Cell_line -> Diff_process -> Diff_run -> Collection_day -> Dilution

CiRA Dataset
├── CL01
│   ├── ECTO
│   │   ├── R3
│   │   │   ├── D1
│   │   │   │   └── X5
│   │   │   ├── D3
│   │   │   │   └── X5
│   │   │   ├── D5
│   │   │   │   └── X5
│   │   │   └── D7
│   │   │       └── X5
│   │   ├── R4
│   │   │   ├── D1
│   │   │   │   └── X5
│   │   │   ├── D3
│   │   │   │   └── X5
│   │   │   ├── D5
│   │   │   │   └── X5
│   │   │   └── D7
│   │   │       └── X5
│   │   └── R5
│   │       ├── D1
│   │       │   └── X5
│   │       ├── D3
│   │       │   └── X5
│   │       ├── D5
│   │       │   └── X5
│   │       └── D7
│   │           └── X5
│   ├── ENDO
│   │   ├── R2
│   │   │   ├── D1
│   │   │   │   └── X5
│   │   │   ├── D3
│   │   │   │   └── X5
│   │   │   └── D4
│   │   │       └── X5
│   │   ├── R3
│   │   │   ├── D1
│   │   │   │   └── X5
│   │   │   ├── D3
│   │   │   │   └── X5
│   │   │   └── D4
│   │   │       └── X5
│   │   └── R4
│   │       ├── D1
│   │       │   └── X5
│   │       ├── D3
│   │       │   └── X5
│   │       └── D4
│   │           └── X5
│   └── MESO
│       ├── R2
│       │   ├── D1
│       │   │   └── X5
│       │   ├── D3
│       │   │   └── X5
│       │   └── D4
│       │       └── X5
│       ├── R3
│       │   ├── D1
│       │   │   └── X5
│       │   ├── D3
│       │   │   └── X5
│       │   └── D4
│       │       └── X5
│       └── R4
│           ├── D1
│           │   └── X5
│           ├── D3
│           │   └── X5
│           └── D4
│               └── X5
├── FRESH
│   ├── ECTO
│   │   └── R0
│   │       └── D0
│   │           └── X5
│   ├── ENDO
│   │   └── R0
│   │       └── D0
│   │           └── X5
│   ├── IPSC
│   │   └── R0
│   │       └── D0
│   │           └── X5
│   └── MESO
│       └── R0
│           └── D0
│               └── X5
├── L01
│   ├── ECTO
│   │   ├── R3
│   │   │   ├── D1
│   │   │   │   └── X5
│   │   │   ├── D3
│   │   │   │   └── X5
│   │   │   ├── D5
│   │   │   │   └── X5
│   │   │   └── D7
│   │   │       └── X5
│   │   ├── R4
│   │   │   ├── D1
│   │   │   │   └── X5
│   │   │   ├── D3
│   │   │   │   └── X5
│   │   │   ├── D5
│   │   │   │   └── X5
│   │   │   └── D7
│   │   │       └── X5
│   │   └── R5
│   │       ├── D1
│   │       │   └── X5
│   │       ├── D3
│   │       │   └── X5
│   │       ├── D5
│   │       │   └── X5
│   │       └── D7
│   │           └── X5
│   ├── ENDO
│   │   ├── R3
│   │   │   ├── D1
│   │   │   │   └── X5
│   │   │   ├── D3
│   │   │   │   └── X5
│   │   │   └── D4
│   │   │       └── X5
│   │   ├── R4
│   │   │   ├── D1
│   │   │   │   └── X5
│   │   │   ├── D3
│   │   │   │   └── X5
│   │   │   └── D4
│   │   │       └── X5
│   │   └── R5
│   │       ├── D1
│   │       │   └── X5
│   │       ├── D3
│   │       │   └── X5
│   │       └── D4
│   │           └── X5
│   └── MESO
│       ├── R3
│       │   ├── D1
│       │   │   └── X5
│       │   ├── D3
│       │   │   └── X5
│       │   └── D4
│       │       └── X5
│       ├── R4
│       │   ├── D1
│       │   │   └── X5
│       │   ├── D3
│       │   │   └── X5
│       │   └── D4
│       │       └── X5
│       └── R5
│           ├── D1
│           │   └── X5
│           ├── D3
│           │   └── X5
│           └── D4
│               └── X5
├── QH01
│   ├── ECTO
│   │   ├── R3
│   │   │   ├── D1
│   │   │   │   └── X5
│   │   │   ├── D3
│   │   │   │   └── X5
│   │   │   ├── D5
│   │   │   │   └── X5
│   │   │   └── D7
│   │   │       └── X5
│   │   ├── R4
│   │   │   ├── D1
│   │   │   │   └── X5
│   │   │   ├── D3
│   │   │   │   └── X5
│   │   │   ├── D5
│   │   │   │   └── X5
│   │   │   └── D7
│   │   │       └── X5
│   │   └── R5
│   │       ├── D1
│   │       │   └── X5
│   │       ├── D3
│   │       │   └── X5
│   │       ├── D5
│   │       │   └── X5
│   │       └── D7
│   │           └── X5
│   ├── ENDO
│   │   ├── R2
│   │   │   ├── D1
│   │   │   │   └── X5
│   │   │   ├── D3
│   │   │   │   └── X5
│   │   │   └── D4
│   │   │       └── X5
│   │   ├── R3
│   │   │   ├── D1
│   │   │   │   └── X5
│   │   │   ├── D3
│   │   │   │   └── X5
│   │   │   └── D4
│   │   │       └── X5
│   │   └── R4
│   │       ├── D1
│   │       │   └── X5
│   │       ├── D3
│   │       │   └── X5
│   │       └── D4
│   │           └── X5
│   └── MESO
│       ├── R2
│       │   ├── D1
│       │   │   └── X5
│       │   ├── D3
│       │   │   └── X5
│       │   └── D4
│       │       └── X5
│       ├── R3
│       │   ├── D1
│       │   │   └── X5
│       │   ├── D3
│       │   │   └── X5
│       │   └── D4
│       │       └── X5
│       └── R4
│           ├── D1
│           │   └── X5
│           ├── D3
│           │   └── X5
│           └── D4
│               └── X5
└── RCiB10
    ├── ECTO
    │   ├── R2
    │   │   └── D3
    │   │       └── X5
    │   ├── R3
    │   │   ├── D1
    │   │   │   └── X5
    │   │   ├── D3
    │   │   │   └── X5
    │   │   ├── D5
    │   │   │   └── X5
    │   │   └── D7
    │   │       └── X5
    │   ├── R4
    │   │   ├── D1
    │   │   │   └── X5
    │   │   ├── D3
    │   │   │   └── X5
    │   │   ├── D5
    │   │   │   └── X5
    │   │   └── D7
    │   │       └── X5
    │   └── R5
    │       ├── D1
    │       │   └── X5
    │       ├── D3
    │       │   └── X5
    │       ├── D5
    │       │   └── X5
    │       └── D7
    │           └── X5
    ├── ENDO
    │   ├── R2
    │   │   └── D3
    │   │       └── X5
    │   ├── R3
    │   │   ├── D1
    │   │   │   └── X5
    │   │   ├── D3
    │   │   │   └── X5
    │   │   └── D4
    │   │       └── X5
    │   ├── R4
    │   │   ├── D1
    │   │   │   └── X5
    │   │   ├── D3
    │   │   │   └── X5
    │   │   └── D4
    │   │       └── X5
    │   └── R5
    │       ├── D1
    │       │   └── X5
    │       ├── D3
    │       │   └── X5
    │       └── D4
    │           └── X5
    └── MESO
        ├── R2
        │   └── D3
        │       └── X5
        ├── R3
        │   ├── D1
        │   │   └── X5
        │   ├── D3
        │   │   └── X5
        │   └── D4
        │       └── X5
        ├── R4
        │   ├── D1
        │   │   └── X5
        │   ├── D3
        │   │   └── X5
        │   └── D4
        │       └── X5
        └── R5
            ├── D1
            │   └── X5
            ├── D3
            │   └── X5
            └── D4
                └── X5

```