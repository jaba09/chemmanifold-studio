# ANNBENCH on sim1

Stages S1/S3 (training + offline scoring): `configs/annbench/s1.sh`, `configs/annbench/s3.sh`.
Stage S4 (CFD): `configs/annbench/s4.sh`, after building the plug-in from this branch into its own folder
so other runs keep their library:

    cd /home/ubuntu/annbench-wt/openfoam/userChemStep
    set +u; . /opt/ofb/ofenv.sh; set -u
    export FOAM_USER_LIBBIN=/home/ubuntu/runs/annbench/lib && mkdir -p $FOAM_USER_LIBBIN
    ./Allwmake          # add -arc if /home/ubuntu/runs/covloop/lib/libuserChemStep.so was built with it

The C core (`fluent/udf/chemmanifold_core.c`) has the archs `bench_latent` and `bench_resfilm`; `scripts/53` writes
`chemmanifold_model.txt` + `chemmanifold_tests.txt` and checks C against PyTorch (dY < 1e-10, T < 0.5 K) first.
