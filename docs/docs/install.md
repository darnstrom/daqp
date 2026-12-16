---
layout: page
title: Installation
permalink: /install/
nav_order: 2
---
<details open markdown="block">
<summary>
Table of contents
</summary>
{: .text-delta }
1. TOC
{:toc}
</details>


## Installing from source 
The installation requires [CMake](https://cmake.org/) and [GCC](https://gcc.gnu.org/).

In the path where you want to keep the source code, run the following commands

```shell
git clone https://github.com/darnstrom/daqp.git
mkdir build
cd build
cmake ..
cmake --build .
```


To copy the header files and libraries into `includedir` and `libdir`, respectively, run the following command in the `build` folder 
```shell
cmake --build . --target install
```

### Tracing the iterations
To debug, for example, cycling, the active-set iterations can be printed to standard error by building with
```shell
cmake .. -DDAQP_TRACE=ON
```
For example, the first iterations can look as follows
```
[daqp 0x7ffd5c1e2a40] begin n=2 m=4 outer=1 primal_tol=1.0e-06 dual_tol=1.0e-12 progress_tol=1.0e-14 cycle_tol=10
     1   active=0 ws={}
         + 2:U  violation=2.83e+00 tol=7.1e-07 noise=0.0e+00
         fval=0.0000000000e+00 progress=1.00e+00 cycle=0
     2   active=1 min_D=1.0e+00 ws={2:U(2.83e+00)}
```
Each iteration starts with its number and the working set, followed by what happens in it: constraints that are added (`+`) and removed (`-`), the progress, and any recovery from cycling or ill-conditioning. A constraint is written as its index (from zero) and its active side (`L` or `U`, or `E` if it is held as an equality and never removed), with its multiplier in parentheses, and `min_D` is the smallest LDL pivot. Equalities that are eliminated before the solve are not shown. All quantities are for the normalized least-distance problem that is solved internally. Proximal-point iterations and branch and bound solve several such problems, each with its own `begin` and `end`. Lines from concurrent solves are interleaved, so trace one solve at a time. The trace can be large, and is off by default.

### For Windows
The commands mentioned above can be executed on Windows by, for example, using [Git BASH](https://gitforwindows.org/) after installing [CMake](https://cmake.org/) and [TDM-GCC](https://jmeubank.github.io/tdm-gcc/download/). Make sure that CMake is added to PATH during installation.) 


## Installing the Eigen interface
In the path where you cloned the source code, run the following commands

```shell
cd build
cmake .. -D EIGEN=ON
cmake --build . --target install
```

## Installing the MATLAB interface
The MATLAB interface can be installed directly in MATLAB by running the following commands in the directory where you want to store the m-files:
```shell
websave('install_daqp','https://raw.githubusercontent.com/darnstrom/daqp/master/interfaces/daqp-matlab/install_daqp.m')
install_daqp
```
It is also possible to generate the mex-file used in the MATLAB interface when building from source by passing the flag `MATLAB` when setting up CMake, or by running the script `make_daqp` in MATLAB.

## Installing the Julia interface
In the REPL run the command 
```julia
] add DAQP 
```

## Installing the Python interface
```shell
pip install daqp 
```

## Installing the Simulink interface
The Simulink interface can be installed directly by running the following commands in MATLAB in the directory where you want to store the interface:
```shell
websave('daqp.tar.gz','https://github.com/darnstrom/daqp/archive/refs/heads/master.tar.gz')
untar('daqp.tar.gz')
cd(fullfile('daqp-master','interfaces','daqp-simulink'))
make_sfunc
```
