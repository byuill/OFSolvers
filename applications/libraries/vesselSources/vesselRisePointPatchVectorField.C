/*---------------------------------------------------------------------------*\
License
    GPL-3.0-or-later. Part of OFSolvers, for use with OpenFOAM v1912.

\*---------------------------------------------------------------------------*/
#include "vesselRisePointPatchVectorField.H"
#include "addToRunTimeSelectionTable.H"
#include "pointPatchFields.H"
#include "Time.H"
#include "polyMesh.H"
#include "fvMesh.H"
#include "hullForce.H"

namespace Foam
{

makePointPatchTypeField(pointPatchVectorField, vesselRisePointPatchVectorField);

}

Foam::vesselRisePointPatchVectorField::vesselRisePointPatchVectorField
(
    const pointPatch& p,
    const DimensionedField<vector, pointMesh>& iF
)
:
    fixedValuePointPatchField<vector>(p, iF),
    weight_(0), moment_(0), heaveK_(1), pitchK_(1), response_(5), smoothing_(2), start_(0),
    centre_(Zero), first_(p.localPoints()), rise_(0), trim_(0), force_(0), torque_(0), index_(-1)
{}

Foam::vesselRisePointPatchVectorField::vesselRisePointPatchVectorField
(
    const pointPatch& p,
    const DimensionedField<vector, pointMesh>& iF,
    const dictionary& dict
)
:
    fixedValuePointPatchField<vector>(p, iF, dict),
    weight_(readScalar(dict.lookup("weight"))),
    moment_(dict.lookupOrDefault<scalar>("moment", 0)),
    heaveK_(readScalar(dict.lookup("heaveStiffness"))),
    pitchK_(readScalar(dict.lookup("pitchStiffness"))),
    response_(dict.lookupOrDefault<scalar>("response", 5)),
    smoothing_(dict.lookupOrDefault<scalar>("smoothing", 2)),
    start_(dict.lookupOrDefault<scalar>("start", 0)),
    centre_(dict.lookupOrDefault<point>("centre", Zero)),
    first_(p.localPoints()),
    rise_(dict.lookupOrDefault<scalar>("rise", 0)),
    trim_(dict.lookupOrDefault<scalar>("trim", 0)),
    force_(dict.lookupOrDefault<scalar>("force", weight_)),
    torque_(dict.lookupOrDefault<scalar>("torque", moment_)),
    index_(-1)
{
    if (!(weight_ > 0 && heaveK_ > 0 && pitchK_ > 0 && response_ > 0 && smoothing_ > 0))
        FatalIOErrorInFunction(dict) << "Vessel weight, stiffness and times must be positive" << exit(FatalIOError);
}

Foam::vesselRisePointPatchVectorField::vesselRisePointPatchVectorField
(
    const vesselRisePointPatchVectorField& o,
    const pointPatch& p,
    const DimensionedField<vector, pointMesh>& iF,
    const pointPatchFieldMapper& mapper
)
:
    fixedValuePointPatchField<vector>(o, p, iF, mapper),
    weight_(o.weight_), moment_(o.moment_), heaveK_(o.heaveK_), pitchK_(o.pitchK_),
    response_(o.response_), smoothing_(o.smoothing_), start_(o.start_), centre_(o.centre_),
    first_(o.first_, mapper), rise_(o.rise_), trim_(o.trim_), force_(o.force_), torque_(o.torque_), index_(-1)
{}

Foam::vesselRisePointPatchVectorField::vesselRisePointPatchVectorField
(
    const vesselRisePointPatchVectorField& o,
    const DimensionedField<vector, pointMesh>& iF
)
:
    fixedValuePointPatchField<vector>(o, iF),
    weight_(o.weight_), moment_(o.moment_), heaveK_(o.heaveK_), pitchK_(o.pitchK_),
    response_(o.response_), smoothing_(o.smoothing_), start_(o.start_), centre_(o.centre_),
    first_(o.first_), rise_(o.rise_), trim_(o.trim_), force_(o.force_), torque_(o.torque_), index_(-1)
{}

void Foam::vesselRisePointPatchVectorField::autoMap(const pointPatchFieldMapper& m)
{
    fixedValuePointPatchField<vector>::autoMap(m);
    first_.autoMap(m);
}

void Foam::vesselRisePointPatchVectorField::rmap(const pointPatchField<vector>& f, const labelList& addr)
{
    fixedValuePointPatchField<vector>::rmap(f, addr);
    first_.rmap(refCast<const vesselRisePointPatchVectorField>(f).first_, addr);
}

Foam::vector Foam::vesselRisePointPatchVectorField::shift(const point& p) const
{
    // Bow-down turn about the centre, then the rise
    const scalar c = Foam::cos(trim_), s = Foam::sin(trim_);
    const vector r(p - centre_);
    return vector(r.x()*(c - 1) + r.z()*s, 0, -r.x()*s + r.z()*(c - 1) + rise_);
}

void Foam::vesselRisePointPatchVectorField::updateCoeffs()
{
    if (this->updated()) return;

    const polyMesh& pMesh = this->internalField().mesh()();
    const Time& time = pMesh.time();
    if (index_ != time.timeIndex() && pMesh.foundObject<volScalarField>("rho"))
    {
        index_ = time.timeIndex();
        const fvMesh& mesh = refCast<const fvMesh>(pMesh);
        labelHashSet hull;
        hull.insert(this->patch().index());
        const hullForce f(mesh, hull, centre_ + vector(0, 0, rise_));
        const scalar dt = time.deltaTValue();

        const scalar share = min(dt/smoothing_, scalar(1));
        force_ += share*(f.pressure.z() + f.shear.z() - force_);
        torque_ += share*(f.moment.y() - torque_);
        if (time.value() > start_)
        {
            const scalar step = min(dt/response_, scalar(1));
            rise_ += step*(force_ - weight_)/heaveK_;
            trim_ += step*(torque_ - moment_)/pitchK_;
        }
        if (Pstream::master())
        {
            if (!file_.valid())
            {
                const fileName folder(time.globalPath()/"postProcessing"/"rise"/time.timeName());
                mkDir(folder);
                file_.reset(new OFstream(folder/"rise.dat"));
                file_() << "# time rise trim(bow-down, rad) lift/weight" << endl;
            }
            if (index_ % 5 == 0)
                file_() << time.value() << ' ' << rise_ << ' ' << trim_ << ' ' << force_/weight_ << endl;
        }
    }

    vectorField move(first_.size());
    forAll(first_, i) move[i] = shift(first_[i]);
    Field<vector>::operator=(move);
    fixedValuePointPatchField<vector>::updateCoeffs();
}

void Foam::vesselRisePointPatchVectorField::write(Ostream& os) const
{
    pointPatchField<vector>::write(os);
    os.writeEntry("weight", weight_);
    os.writeEntry("moment", moment_);
    os.writeEntry("heaveStiffness", heaveK_);
    os.writeEntry("pitchStiffness", pitchK_);
    os.writeEntry("response", response_);
    os.writeEntry("smoothing", smoothing_);
    os.writeEntry("start", start_);
    os.writeEntry("centre", centre_);
    os.writeEntry("rise", rise_);
    os.writeEntry("trim", trim_);
    os.writeEntry("force", force_);
    os.writeEntry("torque", torque_);
    writeEntry("value", os);
}
