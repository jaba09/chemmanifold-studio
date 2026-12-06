#!/bin/bash
# builds e0/libe0_v3.so (E0_LIBNAME=... to rename; libe0_v2.so = the pre-E1 core, no projection option) from the plug-in C core (fluent/udf), the ARC22 kernel and SUNDIALS CVODES
set -e; D=$(cd $(dirname $0) && pwd); R=$D/..
gcc -O2 -fPIC -shared -o $D/${E0_LIBNAME:-libe0_v3.so} $D/e0lib.c $R/fluent/udf/chemmanifold_core.c $R/fluent/udf/chemmanifold_ensemble.c \
  $R/mechanisms/arc_gri30_nox22/arc_gri30_nox22.c -I$R/fluent/udf -I$R/mechanisms/arc_gri30_nox22 -I/usr/lib/x86_64-linux-gnu/openmpi/include \
  -lsundials_cvodes -lsundials_nvecserial -lsundials_sunmatrixdense -lsundials_sunlinsoldense -lsundials_core -L/usr/lib/x86_64-linux-gnu/openmpi/lib -lmpi -lm
