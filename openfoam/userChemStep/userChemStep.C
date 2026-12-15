/*---------------------------------------------------------------------------*\
    OpenFOAM counterpart of Fluent's DEFINE_CHEM_STEP; see userChemStep.H
\*---------------------------------------------------------------------------*/

#include "userChemStep.H"
#include <cctype>
#include <fstream>
#include <sstream>

namespace
{
    // Bins of the shadow DI check: 100 K bands from 600 K, Z bands around
    // Z_st (0.055), inside / outside the training data
    const double shadowZ[] =
        {0, 0.01, 0.02, 0.03, 0.045, 0.055, 0.07, 0.1, 0.15, 0.22, 0.4, 1.01};
    const int nShadowZ = 11;
    const int nShadowT = 18;
}

#ifdef USERCHEMSTEP_ARC
// * * * * * * * * * * * * * * * * userArcODE  * * * * * * * * * * * * * * * //

void Foam::userArcODE::derivatives
(
    const scalar x,
    const scalarField& y,
    scalarField& dydx
) const
{
    double yy[ARC_N_ODE + 1], dd[ARC_N_ODE + 1];
    for (int k = 0; k <= ARC_N_ODE; k++) yy[k] = y[k];
    if (yy[ARC_N_ODE] < 200) yy[ARC_N_ODE] = 200;
    rhs_(p_, yy, dd);
    for (int k = 0; k <= ARC_N_ODE; k++) dydx[k] = dd[k];
}


void Foam::userArcODE::jacobian
(
    const scalar x,
    const scalarField& y,
    scalarField& dfdx,
    scalarSquareMatrix& dfdy
) const
{
    const label n = ARC_N_ODE + 1;
    double yy[ARC_N_ODE + 1], f0[ARC_N_ODE + 1], f1[ARC_N_ODE + 1];
    for (int k = 0; k < n; k++) yy[k] = y[k];
    if (yy[ARC_N_ODE] < 200) yy[ARC_N_ODE] = 200;
    rhs_(p_, yy, f0);
    for (label j = 0; j < n; j++)
    {
        const double y0 = yy[j];
        const double h = (j == ARC_N_ODE) ? 1e-6*max(y0, 300.0) : 1e-7*max(fabs(y0), 1e-9);
        yy[j] = y0 + h;
        rhs_(p_, yy, f1);
        yy[j] = y0;
        for (label i = 0; i < n; i++) dfdy(i, j) = (f1[i] - f0[i])/h;
    }
    for (label i = 0; i < n; i++) dfdx[i] = 0;
}
#endif

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class ChemistryModel>
Foam::userChemStep<ChemistryModel>::userChemStep
(
    typename ChemistryModel::reactionThermo& thermo
)
:
    ode<ChemistryModel>(thermo),
    coeffsDict_(this->subOrEmptyDict("userChemStepCoeffs")),
    Y_(this->nSpecie()),
    model_(nullptr),
    ens_(nullptr),
    nox_(nullptr),
    noxSub_(false),
    map_(this->nSpecie(), -1),
    oodFallback_(coeffsDict_.getOrDefault<bool>("oodFallback", false)),
    odeAbove_(coeffsDict_.getOrDefault<scalar>("odeAbove", GREAT)),
    odeInduction_(coeffsDict_.getOrDefault<scalarList>("odeInduction", scalarList())),
    iFuel_(-1), iO2_(-1), nInduction_(0),
    reportCalls_(coeffsDict_.getOrDefault<label>("reportCalls", 0)),
    tauCellMode_(coeffsDict_.getOrDefault<word>("dtMode", "flow") == "tauCell"),
    tauLimits_(coeffsDict_.getOrDefault<scalarList>("tauCellLimits", scalarList({1e-7, 1.0}))),
    tauMaxScale_(coeffsDict_.getOrDefault<scalar>("tauMaxScale", GREAT)),
    wedgeAngle_(coeffsDict_.getOrDefault<scalar>("wedgeAngle", 5.0)),
    tau_(), tauIndex_(-1), tauCall_(0), tauWarned_(0), tauSumScale_(0), tauN_(0), tauLimited_(0),
    nCalls_(0), nAdvanced_(0), nFrozen_(0), nOOD_(0), nInvalid_(0), nCapped_(0),
    nFallback_(0),
    dtMin_(GREAT), dtMax_(0),
    shadowEvery_(coeffsDict_.getOrDefault<label>("shadowEvery", 0)),
    shadowPerBin_(coeffsDict_.getOrDefault<label>("shadowPerBin", 2)),
    shadowIndex_(-1),
    shadowCount_(),
    shadowSkipped_(0),
    dtHist_(2*80, 0),
    isann_(coeffsDict_.found("isann")),
    isannDict_(coeffsDict_.subOrEmptyDict("isann")),
    isannControl_(isannDict_.getOrDefault<fileName>("control", "isann/control")),
    isannWriteEvery_(isannDict_.getOrDefault<label>("writeEvery", 25)),
    isannActive_(isannDict_.getOrDefault<bool>("startActive", false)), isannVersion_(0), isannStep_(-1),
    iHot_(0), iDI_(0), iOOD_(0), iUntrusted_(0), iANN_(0), iShadow_(0), iShadowBad_(0),
    sentinel_(isannDict_.getOrDefault<scalarList>("sentinel", scalarList())),
    sentinelEvery_(isannDict_.getOrDefault<label>("sentinelEvery", 100)),
    sentinelPerStep_(isannDict_.getOrDefault<label>("sentinelPerStep", 10)),
    iSentinel_(0), sentinelStep_(-1), sentinelCount_(),
    trustTAbs_(isannDict_.getOrDefault<scalar>("trustTAbs", 1.0)),
    trustRel_(isannDict_.getOrDefault<scalar>("trustRel", 0.3)),
    trustOHAbs_(isannDict_.getOrDefault<scalar>("trustOHAbs", 5e-5)),
    trustMin_(isannDict_.getOrDefault<label>("trustMin", 2)),
    iOHmodel_(-1)
{
    for (label b=0; b<6; b++) nFlag_[b] = 0;
    forAll(this->specieThermo(), i)
    {
        if (this->specieThermo()[i].name() == "CH4") iFuel_ = i;
        if (this->specieThermo()[i].name() == "O2") iO2_ = i;
    }
    if (sentinel_.size() && (sentinel_.size() % 4 != 0 || iFuel_ < 0 || iO2_ < 0))
    {
        FatalErrorInFunction
            << "isann.sentinel needs (T_lo T_hi Y_CH4 Y_O2) per range and species CH4, O2" << exit(FatalError);
    }
    if (odeInduction_.size() && (odeInduction_.size() != 4 || iFuel_ < 0 || iO2_ < 0))
    {
        FatalErrorInFunction
            << "odeInduction needs (T_lo T_hi Y_CH4 Y_O2) and species CH4, O2" << exit(FatalError);
    }
    cm_default_options(&options_);
    fileName modelFile;
    if (!coeffsDict_.readIfPresent("model", modelFile))
    {
        Info<< "userChemStep: no model file, using the Fluent manual example" << endl;
        return;
    }
    modelFile.expand();
    options_.T_freeze = coeffsDict_.getOrDefault<scalar>("T_freeze", 600);
    options_.max_substeps = coeffsDict_.getOrDefault<label>("maxSubsteps", 50);
    options_.ood_action = coeffsDict_.getOrDefault<label>("oodAction", 0);
    options_.check_ood = coeffsDict_.getOrDefault<bool>("checkOOD", true);

    char err[512];
    if (cme_is_ensemble_file(modelFile.c_str()))
    {
        ens_ = cme_load(modelFile.c_str(), err, sizeof(err));
        if (!ens_)
        {
            FatalErrorInFunction
                << "cannot load ensemble " << modelFile << ": " << err << exit(FatalError);
        }
        model_ = cme_member(ens_, 0);
        Info<< "userChemStep: ensemble of " << cme_n_members(ens_) << " surrogates, blend "
            << (cme_blend(ens_) == CME_BLEND_MEAN ? "mean" : "gate") << endl;
    }
    else
    {
        model_ = cm_load(modelFile.c_str(), err, sizeof(err));
    }
    if (!model_)
    {
        FatalErrorInFunction
            << "cannot load " << modelFile << ": " << err << exit(FatalError);
    }

    // E6: optional N-species override (a second model whose rate replaces the increments of every
    // N-containing species except N2; N2 closes the N balance). Absent = off, bit-identical to before.
    fileName noxFile;
    if (coeffsDict_.readIfPresent("noxModel", noxFile))
    {
        noxFile.expand();
        if (!cme_is_ensemble_file(noxFile.c_str()))
        {
            FatalErrorInFunction
                << "noxModel " << noxFile << " must be an ensemble file (chemmanifold_ensemble)" << exit(FatalError);
        }
        nox_ = cme_load(noxFile.c_str(), err, sizeof(err));
        if (!nox_)
        {
            FatalErrorInFunction
                << "cannot load noxModel " << noxFile << ": " << err << exit(FatalError);
        }
        if (cme_n_species(nox_) != cm_n_species(model_))
        {
            FatalErrorInFunction << "noxModel species count differs from the model" << exit(FatalError);
        }
        for (label k=0; k<cm_n_species(model_); k++)
        {
            if (word(cme_species_name(nox_, k)) != word(cm_species_name(model_, k)))
            {
                FatalErrorInFunction
                    << "noxModel species " << k << " (" << cme_species_name(nox_, k) << ") differs from the model's ("
                    << cm_species_name(model_, k) << ")" << exit(FatalError);
            }
        }
        double Rtest[CM_MAX_SPECIES], Ytest[CM_MAX_SPECIES];
        for (label k=0; k<cm_n_species(model_); k++) Ytest[k] = 1.0/cm_n_species(model_);
        for (label i=0; i<cme_n_members(nox_); i++)
        {
            if (cm_rate(cme_member(nox_, i), Ytest, 1500.0, cm_dt_max(cme_member(nox_, i)), Rtest) != 0
             && std::string(cm_arch(cme_member(nox_, i))) != "moe_top2")
            {
                FatalErrorInFunction << "noxModel member " << i << " is not an MoE model" << exit(FatalError);
            }
        }
        Info<< "userChemStep: NOx override from " << noxFile << " (" << cme_n_members(nox_)
            << " members) on " << cme_nox_n_override(nox_) << " N species:";
        for (label k=0; k<cm_n_species(model_); k++)
        {
            if (cme_nox_is_override(nox_, k)) Info<< " " << cm_species_name(model_, k);
        }
        Info<< ", N2 takes the N balance" << endl;
    }

    // ANNBENCH S7a: NOx sub-model after the surrogate step (noxSubModel on|off, default off)
    noxSub_ = coeffsDict_.getOrDefault<bool>("noxSubModel", false);
    if (noxSub_)
    {
#ifdef USERCHEMSTEP_ARC
        if (nox_)
        {
            FatalErrorInFunction << "noxSubModel and noxModel are exclusive" << exit(FatalError);
        }
        if (cm_n_species(model_) != ARC_N_ODE)
        {
            FatalErrorInFunction << "noxSubModel needs the 22 ARC species in ARC order" << exit(FatalError);
        }
        for (int k = 0; k < ARC_N_ODE; k++)
        {
            if (word(cm_species_name(model_, k)) != word(arc_species_name(k)))
            {
                FatalErrorInFunction
                    << "noxSubModel: model species " << k << " (" << cm_species_name(model_, k)
                    << ") differs from ARC22's (" << arc_species_name(k) << ")" << exit(FatalError);
            }
        }
        Info<< "userChemStep: NOx sub-model on (NO NO2 N2O HCN N2 re-integrated with ARC22 after the step)"
            << endl;
#else
        FatalErrorInFunction << "noxSubModel needs the -arc build" << exit(FatalError);
#endif
    }

    // Projection of the surrogate output (experiment E1): abundance (default, as trained) | uniform | clip
    const word projection(coeffsDict_.getOrDefault<word>("projection", "abundance"));
    int projMode = CM_PROJ_ABUNDANCE;
    if (projection == "uniform") projMode = CM_PROJ_UNIFORM;
    else if (projection == "clip") projMode = CM_PROJ_CLIP;
    else if (projection != "abundance")
    {
        FatalErrorInFunction
            << "projection " << projection << ": expected abundance, uniform or clip"
            << exit(FatalError);
    }
    if (projMode != CM_PROJ_ABUNDANCE)
    {
        if (ens_) cme_set_projection(ens_, projMode);
        else cm_set_projection(model_, projMode);
        Info<< "userChemStep: projection " << projection << endl;
    }

    // Species by name, ignoring case
    const auto& thermos = this->specieThermo();
    const label nModel = cm_n_species(model_);
    forAll(map_, i)
    {
        const word& name = thermos[i].name();
        for (label k=0; k<nModel; k++)
        {
            const char* mk = cm_species_name(model_, k);
            if (label(name.size()) != label(strlen(mk))) continue;
            bool same = true;
            forAll(name, j)
            {
                if (tolower(name[j]) != tolower(mk[j])) { same = false; break; }
            }
            if (same) { map_[i] = k; break; }
        }
        if (map_[i] < 0)
        {
            FatalErrorInFunction
                << "species " << name << " is not in the model " << modelFile
                << exit(FatalError);
        }
    }
    if (nModel != map_.size())
    {
        FatalErrorInFunction
            << "the model has " << nModel << " species, the case "
            << map_.size() << exit(FatalError);
    }

    Info<< "userChemStep: ChemManifold surrogate " << cm_arch(model_)
        << " from " << modelFile << ", trained dt " << cm_dt_min(model_)
        << "-" << cm_dt_max(model_) << " s, T_freeze " << options_.T_freeze
        << " K, maxSubsteps " << options_.max_substeps
        << (oodFallback_ ? ", OOD cells integrated with the ODE solver" : "")
        << endl;
    if (oodFallback_ && !options_.check_ood)
    {
        FatalErrorInFunction
            << "oodFallback needs checkOOD true" << exit(FatalError);
    }

    if (isann_ && (nox_ || noxSub_))
    {
        FatalErrorInFunction << "isann does not support noxModel" << exit(FatalError);
    }
    if (isann_ && ens_)
    {
        FatalErrorInFunction
            << "isann does not support ensemble model files" << exit(FatalError);
    }
    if (isann_)
    {
        if (!cm_has_ood(model_))
        {
            FatalErrorInFunction
                << "isann needs a model file with OOD tables (the parent)" << exit(FatalError);
        }
        if (oodFallback_)
        {
            FatalErrorInFunction
                << "isann replaces oodFallback: set oodFallback false" << exit(FatalError);
        }
        options_.check_ood = 1;
        store_.reset(new isannStore(Pstream::myProcNo(), this->mesh().time().timeIndex()));
        isannStore& st = *store_;
        st.cap = isannDict_.getOrDefault<label>("capPerBox", 2);
        st.wT = isannDict_.getOrDefault<scalar>("boxT", 25);
        st.wZ = isannDict_.getOrDefault<scalar>("boxSqrtZ", 0.02);
        st.wLogY = isannDict_.getOrDefault<scalar>("boxLogY", 0.25);
        st.wLogDt = isannDict_.getOrDefault<scalar>("boxLogDt", 0.1);
        st.yFloor = isannDict_.getOrDefault<scalar>("boxYFloor", 1e-8);
        const wordList keys(isannDict_.getOrDefault<wordList>
        (
            "boxSpecies", wordList({"CO2", "CO", "OH", "H", "CH4", "O2", "CH2O", "HO2"})
        ));
        for (const word& w : keys)
        {
            forAll(thermos, i)
            {
                if (thermos[i].name() == w) st.keySpecies.push_back(map_[i]);
            }
        }
        forAll(thermos, i)
        {
            if (thermos[i].name() == "OH") iOHmodel_ = map_[i];
        }
        trustN_.setSize(nShadowT*nShadowZ, 0);
        trustBad_.setSize(nShadowT*nShadowZ, 0);
        if (shadowEvery_ <= 0) shadowEvery_ = 10;
        Info<< "userChemStep: ISANN, "
            << (isannActive_ ? "the parent network in use from the start (no DI phase)"
                             : "DI phase (every cell on the ODE solver)")
            << " until " << isannControl_ << " names a model; dedup grid of " << st.keySpecies.size() + 3
            << " coordinates, " << st.cap << " pairs per box" << endl;
    }

#ifdef USERCHEMSTEP_ARC
    shadowArc_ = coeffsDict_.getOrDefault<word>("shadowKernel", "arc") == "arc";
    if (shadowArc_)
    {
        dictionary arcDict(coeffsDict_.subOrEmptyDict("arcCoeffs"));
        if (!arcDict.found("solver")) arcDict.add("solver", "seulex");
        if (!arcDict.found("absTol")) arcDict.add("absTol", 1e-12);
        if (!arcDict.found("relTol")) arcDict.add("relTol", 1e-6);
        const word kernel(arcDict.getOrDefault<word>("kernel", "original"));
        if (kernel == "rebuilt") arcOde_.rhs_ = arc_rhs;
        else if (kernel != "original")
        {
            FatalErrorInFunction << "arcCoeffs/kernel " << kernel << ": original or rebuilt"
                << exit(FatalError);
        }
        arcSolver_ = ODESolver::New(arcOde_, arcDict);
        const auto& th = this->specieThermo();
        if (this->nSpecie() != ARC_N_ODE)
        {
            FatalErrorInFunction << "shadowKernel arc needs exactly the " << ARC_N_ODE
                << " ARC_GRI30_NOx22 species, the case has " << this->nSpecie() << exit(FatalError);
        }
        toArc_.setSize(this->nSpecie(), -1);
        forAll(toArc_, i)
        {
            for (int k = 0; k < ARC_N_ODE; k++)
            {
                if (th[i].name() == word(arc_species_name(k))) { toArc_[i] = k; break; }
            }
            if (toArc_[i] < 0 || mag(th[i].W() - arc_species_W(toArc_[i])) > 1e-3)
            {
                FatalErrorInFunction << "species " << th[i].name()
                    << " missing from ARC_GRI30_NOx22 or with another molecular weight" << exit(FatalError);
            }
        }
        if (shadowEvery_ > 0)
        {
            Info<< "userChemStep: shadow DI reference = ARC_GRI30_NOx22 kernel (" << kernel
                << "), ODE solver " << arcDict.get<word>("solver") << ", absTol "
                << arcDict.get<scalar>("absTol") << ", relTol " << arcDict.get<scalar>("relTol")
                << ", element projection" << endl;
        }
    }
#endif

    if (shadowEvery_ > 0)
    {
        Info<< "userChemStep: shadow DI check every " << shadowEvery_
            << " time steps, up to " << shadowPerBin_
            << " cells per (T, Z, inside/OOD) bin, written to shadowDI.csv"
            << endl;
    }

    fileName testsFile;
    if (coeffsDict_.readIfPresent("tests", testsFile))
    {
        testsFile.expand();
        char rep[1024];
        const int nFail = cm_selftest(model_, testsFile.c_str(), rep, sizeof(rep));
        Info<< "userChemStep: " << rep << endl;
        if (nFail != 0)
        {
            FatalErrorInFunction
                << "self-test failed (" << nFail << ")" << exit(FatalError);
        }
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class ChemistryModel>
Foam::userChemStep<ChemistryModel>::~userChemStep()
{
    if (model_ && nCalls_ > 0) report();     // final counters of this rank (also writes the histogram)
    if (shadowSkipped_ > 0)
    {
        Pout<< "userChemStep: " << shadowSkipped_ << " shadow samples skipped (ARC22 reference FP exception or "
            << "non-finite state; rows with T_DI = -1)" << endl;
    }
    writeDtHistogram();
    if (store_)
    {
        isannBeginStep();     // last status line
        std::vector<std::string> names;
        for (label k=0; k<cm_n_species(model_); k++) names.push_back(cm_species_name(model_, k));
        store_->write(this->mesh().time().path()/"isannPairs.csv", names);
    }
    if (nox_)
    {
        cme_free(nox_);
    }
    if (ens_)
    {
        cme_free(ens_);          // also frees its members, model_ among them
    }
    else if (model_)
    {
        cm_free(model_);
    }
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

template<class ChemistryModel>
void Foam::userChemStep<ChemistryModel>::chemStep
(
    scalarField& yk,
    const scalar T,
    const scalar p,
    const scalar dt
) const
{
    if (model_)
    {
        double Y[CM_MAX_SPECIES];
        forAll(yk, i)
        {
            Y[map_[i]] = yk[i];
        }
        cm_info info;
        const int status = surrogateAdvance(Y, T, p, dt, &info);
        forAll(yk, i)
        {
            yk[i] = Y[map_[i]];
        }

        nCalls_++;
        if (status != 0 || (info.flags & CM_INVALID)) nInvalid_++;
        else if (info.flags & CM_FROZEN) nFrozen_++;
        else nAdvanced_++;
        if (info.flags & CM_OOD_ANY) nOOD_++;
        for (label b=0; b<6; b++)
        {
            if (info.flags & (1u << b)) nFlag_[b]++;
        }
        if (info.flags & CM_DT_CAPPED) nCapped_++;
        dtMin_ = min(dtMin_, dt);
        dtMax_ = max(dtMax_, dt);
        if (reportCalls_ > 0 && nCalls_ >= reportCalls_)
        {
            report();
        }
        return;
    }

    // Fluent manual example of DEFINE_CHEM_STEP (user_chem_step):
    //     dY_k/dt = 1/N - Y_k  =>  Y_k(dt) = (Y_k(0) - 1/N) exp(-dt) + 1/N
    const scalar c = 1.0/yk.size();
    const scalar decay = exp(-dt);

    forAll(yk, i)
    {
        yk[i] = (yk[i] - c)*decay + c;
    }
}


template<class ChemistryModel>
void Foam::userChemStep<ChemistryModel>::writeDtHistogram() const
{
    label total = 0;
    forAll(dtHist_, i) total += dtHist_[i];
    if (total == 0) return;
    // case root: dtHistogram.csv in serial, dtHistogram_processorN.csv per rank in parallel
    const word name
    (
        Pstream::parRun()
      ? word("dtHistogram_processor" + Foam::name(Pstream::myProcNo()) + ".csv")
      : word("dtHistogram.csv")
    );
    OFstream f(this->mesh().time().globalPath()/name);
    f << "log10_dt_lo,log10_dt_hi,cells_below_T_freeze,cells_above_T_freeze" << nl;
    for (label b=0; b<80; b++)
    {
        f << -8 + 0.1*b << ',' << -8 + 0.1*(b + 1) << ',' << dtHist_[b] << ','
          << dtHist_[80 + b] << nl;
    }
}


template<class ChemistryModel>
void Foam::userChemStep<ChemistryModel>::report() const
{
    writeDtHistogram();
    // Per processor: chemistry runs cell by cell, so no reduction here
    Pout<< "userChemStep: " << nCalls_ << " calls, " << nAdvanced_
        << " advanced, " << nFrozen_ << " frozen, OOD " << nOOD_
        << " (" << (nAdvanced_ ? 100.0*nOOD_/nAdvanced_ : 0.0)
        << " % of advanced), ODE fallback " << nFallback_ << " (induction " << nInduction_ << "), invalid " << nInvalid_ << ", dt capped " << nCapped_
        << ", dt " << dtMin_ << "-" << dtMax_ << " s; OOD by check: T "
        << nFlag_[0] << ", T|Z " << nFlag_[1] << ", p " << nFlag_[2]
        << ", species " << nFlag_[3] << ", manifold " << nFlag_[4]
        << ", data " << nFlag_[5] << endl;
    nCalls_ = nAdvanced_ = nFrozen_ = nOOD_ = nInvalid_ = nCapped_ = 0;
    nFallback_ = 0;
    nInduction_ = 0;
    for (label b=0; b<6; b++) nFlag_[b] = 0;
    dtMin_ = GREAT;
    dtMax_ = 0;
}


template<class ChemistryModel>
void Foam::userChemStep<ChemistryModel>::shadow
(
    const scalarField& c,
    const scalar T,
    const scalar p,
    const scalar deltaT
) const
{
    const label timeIndex = this->mesh().time().timeIndex();
    if (timeIndex % shadowEvery_ != 0) return;
    if (timeIndex != shadowIndex_)
    {
        shadowIndex_ = timeIndex;
        shadowCount_.setSize(2*nShadowT*nShadowZ);
        shadowCount_ = 0;
    }

    const label nSpecie = this->nSpecie();
    const auto& thermos = this->specieThermo();
    scalar rho = 0;
    for (label i=0; i<nSpecie; i++) rho += c[i]*thermos[i].W();
    if (rho < VSMALL) return;

    double Y0[CM_MAX_SPECIES];
    for (label i=0; i<nSpecie; i++) Y0[map_[i]] = c[i]*thermos[i].W()/rho;
    cm_info oi{};
    surrogateOOD(Y0, T, p, &oi);
    const int ood = (oi.flags & CM_OOD_ANY) ? 1 : 0;
    const int bt = std::min(nShadowT - 1, std::max(0, int((T - 600.0)/100.0)));
    int bz = 0;
    while (bz < nShadowZ - 1 && oi.Z >= shadowZ[bz + 1]) bz++;
    label& n = shadowCount_[(ood*nShadowT + bt)*nShadowZ + bz];
    if (n >= shadowPerBin_) return;
    n++;

    // Surrogate step from this state
    double Ys[CM_MAX_SPECIES];
    for (label k=0; k<nSpecie; k++) Ys[k] = Y0[k];
    cm_info si{};
    surrogateAdvance(Ys, T, p, deltaT, &si);

    // Reference from the same state: ARC22 kernel (shadowKernel arc) or GA18 (odeCoeffs)
    scalar Td = T;
    double Yd[CM_MAX_SPECIES];
    bool done = false;
#ifdef USERCHEMSTEP_ARC
    if (shadowArc_)
    {
        double Ya[ARC_N_ODE], el0[4];
        for (label i=0; i<nSpecie; i++) Ya[toArc_[i]] = max(c[i], 0.0)*thermos[i].W()/rho;
        scalarField y(ARC_N_ODE + 1);
        for (int k = 0; k < ARC_N_ODE; k++) y[k] = Ya[k];
        y[ARC_N_ODE] = T;
        arc_elements(Ya, el0);
        arcOde_.p_ = p;
        scalar dtEst = deltaT;
        // Guard (2026-12-06): an extreme surrogate-driven state made exp() in arc_rhs overflow inside seulex and
        // FOAM_SIGFPE killed the run (Case A ens_noxb, 0.3116 s). The reference solve runs with FP traps held;
        // an FP exception or a non-finite/unphysical result skips the sample: the row is written with T_DI = -1 and
        // Yd = -1 (shadow_to_npz.py counts it as a fail and leaves it out of the NO ratio).
        fenv_t feSaved;
        feholdexcept(&feSaved);
        arcSolver_->solve(0, deltaT, y, dtEst);
        bool fpBad = fetestexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO);
        feclearexcept(FE_ALL_EXCEPT);
        fesetenv(&feSaved);
        for (int k = 0; k <= ARC_N_ODE; k++) fpBad = fpBad || !std::isfinite(y[k]);
        fpBad = fpBad || y[ARC_N_ODE] < 200 || y[ARC_N_ODE] > 5000;
        if (fpBad)
        {
            shadowSkipped_++;
            for (label i=0; i<nSpecie; i++) Yd[map_[i]] = -1;
            Td = -1;
        }
        else
        {
            for (int k = 0; k < ARC_N_ODE; k++) Ya[k] = max(y[k], 0.0);
            arc_project(Ya, el0);
            for (label i=0; i<nSpecie; i++) Yd[map_[i]] = max(Ya[toArc_[i]], 0.0);
            Td = y[ARC_N_ODE];
        }
        done = true;
    }
#endif
    if (!done)
    {
        scalarField cd(c);
        scalar pd = p, dtd = deltaT, subd = deltaT;
        ode<ChemistryModel>::solve(cd, Td, pd, dtd, subd);
        scalar rhod = 0;
        for (label i=0; i<nSpecie; i++) rhod += cd[i]*thermos[i].W();
        for (label i=0; i<nSpecie; i++) Yd[map_[i]] = cd[i]*thermos[i].W()/max(rhod, VSMALL);
    }
    const label shadowBin = (ood*nShadowT + bt)*nShadowZ + bz;

    if (!shadowFile_)
    {
        shadowFile_.reset(new OFstream(this->mesh().time().path()/"shadowDI.csv"));
        OFstream& f = shadowFile_();
        f << "time,T,p,dt,Z,ood_flags,bin,manifold_ratio,data_ratio,T_surrogate,T_DI";
        for (label k=0; k<nSpecie; k++) f << ",Y0_" << cm_species_name(model_, k);
        for (label k=0; k<nSpecie; k++) f << ",Ys_" << cm_species_name(model_, k);
        for (label k=0; k<nSpecie; k++) f << ",Yd_" << cm_species_name(model_, k);
        f << nl;
    }
    if (isann_ && isannActive_)
    {
        // The shadow pair is a GA18 label too; and it rates the network in this bin
        isannKeep(Y0, T, p, deltaT, oi.Z, Yd, Td, 3);
        iShadow_++;
        if (!ood)
        {
            const bool bad = mag(si.T_out - Td) > max(trustTAbs_, trustRel_*mag(Td - T))
                || (iOHmodel_ >= 0 && mag(Ys[iOHmodel_] - Yd[iOHmodel_])
                    > max(trustOHAbs_, trustRel_*mag(Yd[iOHmodel_] - Y0[iOHmodel_])));
            const label b = trustBin(T, oi.Z);
            trustN_[b] = 0.9*trustN_[b] + 1;
            trustBad_[b] = 0.9*trustBad_[b] + (bad ? 1 : 0);
            if (bad) iShadowBad_++;
        }
    }
    OFstream& f = shadowFile_();
    f.precision(9);
    f << this->mesh().time().value() << ',' << T << ',' << p << ',' << deltaT << ','
      << oi.Z << ',' << oi.flags << ',' << shadowBin << ',' << oi.manifold_ratio << ',' << oi.data_ratio << ','
      << si.T_out << ',' << Td;
    for (label k=0; k<nSpecie; k++) f << ',' << Y0[k];
    for (label k=0; k<nSpecie; k++) f << ',' << Ys[k];
    for (label k=0; k<nSpecie; k++) f << ',' << Yd[k];
    f << nl;
}


template<class ChemistryModel>
Foam::label Foam::userChemStep<ChemistryModel>::trustBin(const scalar T, const scalar Z)
{
    const int bt = std::min(nShadowT - 1, std::max(0, int((T - 600.0)/100.0)));
    int bz = 0;
    while (bz < nShadowZ - 1 && Z >= shadowZ[bz + 1]) bz++;
    return bt*nShadowZ + bz;
}


template<class ChemistryModel>
void Foam::userChemStep<ChemistryModel>::massFractions(const scalarField& c, double* Y) const
{
    const auto& thermos = this->specieThermo();
    scalar rho = 0;
    forAll(c, i) rho += c[i]*thermos[i].W();
    forAll(c, i) Y[map_[i]] = c[i]*thermos[i].W()/max(rho, VSMALL);
}


template<class ChemistryModel>
void Foam::userChemStep<ChemistryModel>::isannKeep
(
    const double* Y0, const scalar T0, const scalar p, const scalar dt,
    const scalar Z, const double* Y1, const scalar T1, const int reason
) const
{
    const label n = cm_n_species(model_);
    const label step = this->mesh().time().timeIndex();
    const scalar time = this->mesh().time().value();
    const int version = isannVersion_;
    store_->offer
    (
        store_->key(T0, Z, Y0, dt),
        [&](isannRecord& r)
        {
            r.step = step; r.time = time; r.reason = reason; r.version = version;
            r.T0 = T0; r.p = p; r.dt = dt; r.Z = Z; r.T1 = T1;
            r.Y0.assign(Y0, Y0 + n);
            r.Y1.assign(Y1, Y1 + n);
        }
    );
}


template<class ChemistryModel>
void Foam::userChemStep<ChemistryModel>::isannPoll(const label timeIndex) const
{
    std::ifstream in(fileName(this->mesh().time().globalPath()/isannControl_).c_str());
    if (!in) return;
    label version = 0, fromStep = 0;
    std::string modelFile, keyword;
    while (in >> keyword)
    {
        if (keyword == "version") in >> version;
        else if (keyword == "model") in >> modelFile;
        else if (keyword == "fromStep") in >> fromStep;
    }
    if (version <= isannVersion_ || timeIndex < fromStep || modelFile.empty()) return;

    fileName path(modelFile);
    if (!path.isAbsolute()) path = this->mesh().time().globalPath()/path;
    char err[512];
    cm_model* m = cm_load(path.c_str(), err, sizeof(err));
    if (!m || cm_n_species(m) != cm_n_species(model_))
    {
        Pout<< "userChemStep: ISANN cannot load " << path << ": "
            << (m ? "different species" : err) << ", keeping version " << isannVersion_ << endl;
        if (m) cm_free(m);
        return;
    }
    for (label k=0; k<cm_n_species(m); k++)
    {
        if (strcmp(cm_species_name(m, k), cm_species_name(model_, k)) != 0)
        {
            Pout<< "userChemStep: ISANN " << path << " orders the species differently, ignored" << endl;
            cm_free(m);
            return;
        }
    }
    cm_free(model_);
    model_ = m;
    isannVersion_ = version;
    isannActive_ = true;
    trustN_ = 0;
    trustBad_ = 0;
    if (Pstream::master())
    {
        Info<< "userChemStep: ISANN version " << version << " (" << path
            << ") in use from step " << timeIndex << endl;
    }
}


template<class ChemistryModel>
void Foam::userChemStep<ChemistryModel>::isannBeginStep() const
{
    const label timeIndex = this->mesh().time().timeIndex();
    if (isannStep_ >= 0)
    {
        if (!isannStatus_)
        {
            // appended to, so a restarted run keeps the status of the steps before the restart
            const fileName path(this->mesh().time().path()/"isannStatus.csv");
            const bool exists = isFile(path);
            isannStatus_.reset(new OFstream(path, IOstreamOption(), IOstreamOption::APPEND));
            if (!exists)
            {
                isannStatus_() << "step,version,hot,di_phase,ood,untrusted,ann,shadow,shadow_bad,"
                    "candidates,stored,boxes,replaced,untrusted_bins,sentinel,new_boxes" << nl;
            }
        }
        label nUntrusted = 0;
        forAll(trustBad_, b)
        {
            if (trustBad_[b] >= trustMin_ && trustBad_[b] > 0.5*trustN_[b]) nUntrusted++;
        }
        isannStatus_() << isannStep_ << ',' << isannVersion_ << ',' << iHot_ << ',' << iDI_ << ','
            << iOOD_ << ',' << iUntrusted_ << ',' << iANN_ << ',' << iShadow_ << ',' << iShadowBad_ << ','
            << store_->nCandidates << ',' << store_->nStored() << ',' << store_->nBoxes() << ','
            << store_->nReplaced << ',' << nUntrusted << ',' << iSentinel_ << ','
            << store_->nNewBoxes << endl;
        if (isannWriteEvery_ > 0 && isannStep_ % isannWriteEvery_ == 0)
        {
            std::vector<std::string> names;
            for (label k=0; k<cm_n_species(model_); k++) names.push_back(cm_species_name(model_, k));
            store_->write(this->mesh().time().path()/"isannPairs.csv", names);
        }
    }
    iHot_ = iDI_ = iOOD_ = iUntrusted_ = iANN_ = iShadow_ = iShadowBad_ = iSentinel_ = 0;
    isannStep_ = timeIndex;
    isannPoll(timeIndex);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class ChemistryModel>
void Foam::userChemStep<ChemistryModel>::solveCell
(
    scalarField& c,
    scalar& T,
    scalar& p,
    scalar& deltaT,
    scalar& subDeltaT
) const
{
    const label nSpecie = this->nSpecie();
    const auto& thermos = this->specieThermo();

    // Concentrations [kmol/m3] -> mass fractions, at the cell density
    scalar rho = 0;
    for (label i=0; i<nSpecie; i++)
    {
        rho += c[i]*thermos[i].W();
    }
    if (rho < VSMALL)
    {
        return;
    }
    for (label i=0; i<nSpecie; i++)
    {
        Y_[i] = c[i]*thermos[i].W()/rho;
    }

    {
        const label b = std::min(79, std::max(0, int(floor((log10(max(deltaT, 1e-30)) + 8.0)/0.1))));
        dtHist_[(T >= options_.T_freeze ? 80 : 0) + b]++;
    }

    if (isann_)
    {
        if (this->mesh().time().timeIndex() != isannStep_) isannBeginStep();
        double Y0[CM_MAX_SPECIES];
        forAll(Y_, i) Y0[map_[i]] = Y_[i];
        cm_info info{};
        int reason = -1;
        if (T >= options_.T_freeze)
        {
            iHot_++;
            surrogateOOD(Y0, T, p, &info);
            if (!isannActive_) reason = 0;
            else if (info.flags & CM_OOD_ANY) reason = 1;
            else
            {
                const label b = trustBin(T, info.Z);
                if (trustBad_[b] >= trustMin_ && trustBad_[b] > 0.5*trustN_[b]) reason = 2;
            }
        }
        else if (!isannActive_)
        {
            // DI phase: cold cells on GA18 too, as in the DI run, but not kept
            ode<ChemistryModel>::solve(c, T, p, deltaT, subDeltaT);
            return;
        }
        if
        (
            reason < 0 && isannActive_ && sentinel_.size()
         && sentinelEvery_ > 0 && this->mesh().time().timeIndex() % sentinelEvery_ == 0
        )
        {
            // ranges of 4 values (T_lo T_hi Y_CH4 Y_O2), each with its own quota per step
            const label nR = sentinel_.size()/4;
            if (sentinelCount_.size() != nR) sentinelCount_.setSize(nR, 0);
            if (sentinelStep_ != this->mesh().time().timeIndex())
            {
                sentinelStep_ = this->mesh().time().timeIndex();
                sentinelCount_ = 0;
            }
            for (label r=0; r<nR; r++)
            {
                const scalar* s = &sentinel_[4*r];
                if
                (
                    sentinelCount_[r] < sentinelPerStep_ && T >= s[0] && T < s[1]
                 && Y_[iFuel_] > s[2] && Y_[iO2_] > s[3]
                )
                {
                    reason = 4;
                    sentinelCount_[r]++;
                    iSentinel_++;
                    break;
                }
            }
        }
        if (reason < 0 && isannActive_ && shadowEvery_ > 0 && T >= options_.T_freeze)
        {
            shadow(c, T, p, deltaT);
        }
        if (reason >= 0)
        {
            const scalar T0 = T;
            ode<ChemistryModel>::solve(c, T, p, deltaT, subDeltaT);
            double Y1[CM_MAX_SPECIES];
            massFractions(c, Y1);
            isannKeep(Y0, T0, p, deltaT, info.Z, Y1, T, reason);
            if (reason == 0) iDI_++;
            else if (reason == 1) iOOD_++;
            else if (reason == 2) iUntrusted_++;
            return;
        }
        if (T >= options_.T_freeze) iANN_++;
        chemStep(Y_, T, p, deltaT);
        for (label i=0; i<nSpecie; i++)
        {
            c[i] = max(0.0, rho*Y_[i]/thermos[i].W());
        }
        subDeltaT = deltaT;
        return;
    }

    // Shadow DI check (comparison only; the cell's update below is unchanged)
    if (shadowEvery_ > 0 && model_ && T >= options_.T_freeze)
    {
        shadow(c, T, p, deltaT);
    }

    // Cells outside the training data: integrate them with the ODE solver
    if (oodFallback_ && model_ && T >= options_.T_freeze)
    {
        double Y[CM_MAX_SPECIES];
        forAll(Y_, i)
        {
            Y[map_[i]] = Y_[i];
        }
        cm_info info{};     // cm_ood only sets the OOD bits it finds
        surrogateOOD(Y, T, p, &info);
        const bool induction = odeInduction_.size() && T >= odeInduction_[0] && T < odeInduction_[1]
            && Y_[iFuel_] > odeInduction_[2] && Y_[iO2_] > odeInduction_[3];
        if ((info.flags & CM_OOD_ANY) || T >= odeAbove_ || induction)
        {
            nCalls_++;
            nAdvanced_++;
            if (info.flags & CM_OOD_ANY) nOOD_++;
            else if (induction) nInduction_++;
            nFallback_++;
            for (label b=0; b<6; b++)
            {
                if (info.flags & (1u << b)) nFlag_[b]++;
            }
            ode<ChemistryModel>::solve(c, T, p, deltaT, subDeltaT);
            if (reportCalls_ > 0 && nCalls_ >= reportCalls_)
            {
                report();
            }
            return;
        }
    }

    chemStep(Y_, T, p, deltaT);

    for (label i=0; i<nSpecie; i++)
    {
        c[i] = max(0.0, rho*Y_[i]/thermos[i].W());
    }

    // The whole step is taken in one call (no sub-stepping); report deltaT
    // as the chemical time scale so local time stepping is not restricted
    subDeltaT = deltaT;
}


template<class ChemistryModel>
void Foam::userChemStep<ChemistryModel>::updateTau() const
{
    const fvMesh& mesh = this->mesh();
    const label ti = mesh.time().timeIndex();
    if (ti == tauIndex_) return;
    if (tauIndex_ >= 0 && tauCall_ != mesh.nCells() && tauWarned_ < 5)
    {
        WarningInFunction << "userChemStep dtMode tauCell: " << tauCall_ << " calls for "
            << mesh.nCells() << " cells in the last step; the cell order may be wrong" << endl;
        tauWarned_++;
    }
    if (tauIndex_ >= 0 && tauN_ > 0)
    {
        Info<< "userChemStep tauCell: mean applied dt_flow/tau_cell " << tauSumScale_/tauN_
            << ", positivity-limited cells " << tauLimited_ << endl;
    }
    tauIndex_ = ti;
    tauCall_ = 0;
    tauSumScale_ = 0;
    tauN_ = 0;
    tauLimited_ = 0;
    const volVectorField& U = mesh.lookupObject<volVectorField>("U");
    const volScalarField& rho = mesh.lookupObject<volScalarField>("rho");
    const scalarField alpha(this->thermo().alpha().primitiveField());
    scalarField alphat(mesh.nCells(), 0.0);
    if (mesh.foundObject<volScalarField>("alphat"))
    {
        alphat = mesh.lookupObject<volScalarField>("alphat").primitiveField();
    }
    const scalarField& V = mesh.V();
    const vectorField& C = mesh.C();
    tau_.setSize(mesh.nCells());
    const scalar th = wedgeAngle_*constant::mathematical::pi/180.0;
    forAll(tau_, i)
    {
        scalar dx;
        if (th > 0)
        {
            const scalar r = max(Foam::sqrt(sqr(C[i].y()) + sqr(C[i].z())), 1e-9);
            dx = Foam::sqrt(V[i]/(r*th));
        }
        else
        {
            dx = Foam::cbrt(V[i]);
        }
        const scalar D = max(alpha[i] + alphat[i], 1e-12)/max(rho[i], 1e-6);
        const scalar tconv = dx/max(mag(U[i]), 1e-9);
        const scalar tdiff = sqr(dx)/D;
        tau_[i] = min(max(0.1*min(tconv, tdiff), tauLimits_[0]), tauLimits_[1]);
    }
}


template<class ChemistryModel>
void Foam::userChemStep<ChemistryModel>::solve
(
    scalarField& c,
    scalar& T,
    scalar& p,
    scalar& deltaT,
    scalar& subDeltaT
) const
{
    if (!tauCellMode_)
    {
        solveCell(c, T, p, deltaT, subDeltaT);
        return;
    }
    // Fluent's steady stiff chemistry: advance over tau_cell, source = dY(tau)/tau
    updateTau();
    const label i = tauCall_++;
    scalar dt = (i < tau_.size()) ? tau_[i] : deltaT;
    const scalarField c0(c);
    scalar sub = dt;
    solveCell(c, T, p, dt, sub);
    // the source dY(tau)/tau applied over the solver's deltaT is a linear extrapolation by
    // s = deltaT/tau; it is limited so that no major species goes negative (positivity-preserving), which also bounds the heat released to complete consumption
    scalar s = deltaT/max(dt, VSMALL);
    // (only species above 0.1 % by mass set the limit; minor species are clipped at zero)
    const auto& th = this->specieThermo();
    scalar rho0 = 0;
    forAll(c0, k) rho0 += c0[k]*th[k].W();
    scalar sLim = GREAT;
    forAll(c, k)
    {
        const scalar d = c[k] - c0[k];
        if (d < 0 && c0[k]*th[k].W() > 1e-3*rho0) sLim = min(sLim, c0[k]/(-d));
    }
    // optional cap on the extrapolation (tauMaxScale): s > ~2 also overshoots the radical pool,
    // which makes the next call's integration stiff and the pseudo-transient unstable
    sLim = min(sLim, tauMaxScale_);
    if (s > sLim) { s = sLim; tauLimited_++; }
    tauSumScale_ += s;
    tauN_++;
    forAll(c, k)
    {
        c[k] = max(0.0, c0[k] + (c[k] - c0[k])*s);
    }
    subDeltaT = deltaT;
}


// ************************************************************************* //
