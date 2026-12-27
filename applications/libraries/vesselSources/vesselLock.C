/*---------------------------------------------------------------------------*\
License
    GPL-3.0-or-later. Part of OFSolvers, for use with OpenFOAM v1912.

\*---------------------------------------------------------------------------*/
#include "vesselLock.H"
#include "fvMatrices.H"
#include "mathematicalConstants.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
namespace fv
{
    defineTypeNameAndDebug(vesselLock, 0);
    addToRunTimeSelectionTable(option, vesselLock, dictionary);
}

//- Distance to an upright slab from a to b (plan view), given half thickness
static scalar slab
(
    const scalar x, const scalar y,
    const scalar ax, const scalar ay,
    const scalar dx, const scalar dy,       // unit direction
    const scalar length, const scalar half
)
{
    const scalar along = (x - ax)*dx + (y - ay)*dy;
    const scalar across = mag((y - ay)*dx - (x - ax)*dy);
    return max(max(-along, along - length), across - half);
}
}

Foam::fv::vesselLock::vesselLock
(
    const word& name,
    const word& modelType,
    const dictionary& dict,
    const fvMesh& mesh
)
:
    cellSetOption(name, modelType, dict, mesh),
    speed_(coeffs_, -coeffs_.getOrDefault<scalar>("velocity", 0)),
    lastIndex_(-1),
    solid_
    (
        IOobject
        (
            "lockSolid",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar(dimless, Zero)
    )
{
    read(dict);
    fieldNames_.setSize(1, "U");
    applied_.setSize(1, false);
    bed_ = gMin(mesh.points().component(vector::Z)());

    if (Pstream::master())
    {
        const fileName folder
        (
            mesh.time().globalPath()/"postProcessing"/"lock"
           /mesh.time().timeName()
        );
        mkDir(folder);
        file_.reset(new OFstream(folder/"lock.dat"));
        file_() << "# time";
        for (const gate& g : gates_)
        {
            file_() << "  " << g.name.c_str()
                << ": opening level(-x) level(+x) discharge";
        }
        file_() << "  chamber level" << endl;
    }
}

bool Foam::fv::vesselLock::read(const dictionary& dict)
{
    if (!cellSetOption::read(dict)) return false;

    coeffs_.readEntry("centre", centre_);
    coeffs_.readEntry("length", length_);
    coeffs_.readEntry("width", width_);
    coeffs_.readEntry("floor", floor_);
    coeffs_.readEntry("top", top_);
    velocity_ = coeffs_.getOrDefault<scalar>("velocity", 0);
    clockStart_ = coeffs_.getOrDefault<scalar>("clockStart", 0);
    approach_ = coeffs_.getOrDefault<scalar>("approach", width_);
    smear_ = coeffs_.getOrDefault<scalar>("smear", 0.4);
    interval_ = coeffs_.getOrDefault<label>("interval", 10);
    hullLow_ = vector2D(GREAT, GREAT);
    hullHigh_ = vector2D(-GREAT, -GREAT);
    if (coeffs_.found("hullBox"))
    {
        const List<vector2D> box(coeffs_.lookup("hullBox"));
        if (box.size() != 2)
            FatalIOErrorInFunction(coeffs_) << "hullBox needs two corners" << exit(FatalIOError);
        hullLow_ = box[0];
        hullHigh_ = box[1];
    }

    const dictionary& all = coeffs_.subDict("gates");
    gates_.clear();
    for (const entry& e : all)
    {
        const dictionary& d = e.dict();
        gate g;
        g.name = e.keyword();
        d.readEntry("type", g.type);
        d.readEntry("x", g.x);
        d.readEntry("thickness", g.thickness);
        g.facing = sign(d.getOrDefault<scalar>("facing", 1));
        d.readEntry("opening", g.opening);
        g.open = g.rate = 0;

        bool ok =
            g.thickness > 0 && g.opening.size()
         && (
                g.type == "sector" || g.type == "miter"
             || g.type == "slide" || g.type == "lift"
            );
        forAll(g.opening, i)
        {
            ok = ok && g.opening[i].second() >= 0 && g.opening[i].second() <= 1
             && (!i || g.opening[i].first() > g.opening[i-1].first());
        }
        if (!ok)
        {
            FatalIOErrorInFunction(d)
                << "Gate " << g.name << " needs type sector, miter, slide or"
                << " lift, a thickness, and a timetable with rising times and"
                << " openings between 0 and 1" << exit(FatalIOError);
        }
        gates_.append(g);
    }
    if (width_ <= 0 || length_ <= 0 || smear_ <= 0 || top_ <= floor_)
    {
        FatalIOErrorInFunction(coeffs_)
            << "Check lock width, length, smear, floor and top"
            << exit(FatalIOError);
    }
    return true;
}

Foam::scalar Foam::fv::vesselLock::clock() const
{
    return max(mesh_.time().value() - clockStart_, scalar(0));
}

void Foam::fv::vesselLock::setGates()
{
    const scalar t = clock();
    for (gate& g : gates_)
    {
        const auto& s = g.opening;
        g.rate = 0;
        if (t <= s.first().first()) g.open = s.first().second();
        else if (t >= s.last().first()) g.open = s.last().second();
        else
        {
            label i = 1;
            while (s[i].first() < t) ++i;
            const scalar dt = s[i].first() - s[i-1].first();
            const scalar r = (t - s[i-1].first())/dt;
            const scalar d = s[i].second() - s[i-1].second();
            // Smooth start and stop
            g.open = s[i-1].second() + d*r*r*(3 - 2*r);
            g.rate = d*6*r*(1 - r)/dt;
        }
    }
}

Foam::scalar Foam::fv::vesselLock::gateDistance
(
    const gate& g,
    const point& p,
    vector& U
) const
{
    using constant::mathematical::pi;
    const scalar W = 0.5*width_;
    const scalar half = 0.5*g.thickness;
    const scalar x = (p.x() - g.x)*g.facing;
    const scalar side = p.y() < 0 ? -1 : 1;
    const scalar y = mag(p.y());
    U = Zero;

    if (g.type == "lift")
    {
        const scalar base = floor_ + g.open*(top_ - floor_);
        U.z() = g.rate*(top_ - floor_);
        return max(max(mag(x) - half, base - p.z()), y - W);
    }
    if (g.type == "slide")
    {
        U.y() = side*g.rate*W;
        return max(mag(x) - half, g.open*W - y);
    }
    if (g.type == "sector")
    {
        // Pivot on the wall face; the skin runs from the wall to mid-channel
        // when closed and turns 60 degrees into its recess.
        const scalar R = W/Foam::cos(pi/6);
        const scalar turn = g.open*pi/3, spin = g.rate*pi/3;
        const scalar dx = x, dy = W - y;            // from the pivot
        const scalar r = Foam::sqrt(dx*dx + dy*dy);
        const scalar a = Foam::atan2(dx, dy);       // 0 towards mid-channel
        const scalar low = pi/6 + turn, high = pi/2 + turn;
        U.x() = g.facing*dy*spin;
        U.y() = side*dx*spin;
        return max(mag(r - R) - half, r*max(low - a, a - high));
    }
    // miter: hinge at the wall, 18 degrees off square, turning into a recess
    const scalar shut = 18*pi/180;
    const scalar leaf = (W + half)/Foam::cos(shut);
    const scalar a = shut + g.open*(pi/2 - shut), spin = g.rate*(pi/2 - shut);
    const scalar hy = W + half;
    U.x() = g.facing*(hy - y)*spin;
    U.y() = side*x*spin;
    return slab
    (
        x, y, 0, hy, Foam::sin(a), -Foam::cos(a), leaf, half
    );
}

Foam::scalar Foam::fv::vesselLock::distance(const point& p, vector& U) const
{
    U = Zero;
    const scalar alongside = mag(p.x()) - (0.5*length_ + approach_);
    // Walls fill the channel outside the chamber; the floor fills it below.
    scalar d = max
    (
        max(alongside, p.z() - top_),
        // A floor at the bed is the bed itself: blending it would lift it a cell
        min
        (
            0.5*width_ - mag(p.y()),
            floor_ > bed_ + 1e-3 ? p.z() - floor_ : GREAT
        )
    );
    for (const gate& g : gates_)
    {
        if (mag(p.x() - g.x) > width_ + g.thickness || p.z() > top_ + smear_)
        {
            continue;
        }
        vector Ug;
        const scalar dg = max(gateDistance(g, p, Ug), p.z() - top_);
        if (dg < d)
        {
            d = dg;
            U = Ug;
        }
    }
    return d;
}

void Foam::fv::vesselLock::addSup
(
    const volScalarField& rho,
    fvMatrix<vector>& eqn,
    const label
)
{
    setGates();
    const scalar at = place();
    const scalar dt = mesh_.time().deltaTValue();
    const scalarField& V = mesh_.V();
    scalarField& diag = eqn.diag();
    vectorField& source = eqn.source();

    for (const label celli : cells_)
    {
        point p(mesh_.C()[celli]);
        p.x() -= at;
        vector U;
        const scalar d = distance(p, U);
        // Fully solid inside the stated shape; the blend lies outside it, so
        // a closed gate stays tight.
        const scalar s = min(max(1 - 0.5*d/smear_, scalar(0)), scalar(1));
        solid_[celli] = s;
        if (s > 0)
        {
            // Blend to the wall velocity by the solid share within one step.
            const scalar c = s/(1 - s + 1e-4)/dt*rho[celli]*V[celli];
            U.x() += velocity();
            diag[celli] -= c;
            source[celli] -= c*U;
        }
    }

    const label index = mesh_.time().timeIndex();
    if (index != lastIndex_ && index % interval_ == 0)
    {
        lastIndex_ = index;
        report(rho, eqn.psi());
    }
}

void Foam::fv::vesselLock::report
(
    const volScalarField& rho,
    const vectorField& U
)
{
    const scalar at = place();
    const scalar top = gMax(mesh_.points().component(vector::Z)());
    const scalar reach = 0.5*width_/Foam::cos(constant::mathematical::pi/6);
    const label n = gates_.size();
    // Water and total volume: chamber, then behind and ahead of each gate
    scalarField water(2*n + 1, Zero), total(2*n + 1, Zero), Q(n, Zero), slab(n, Zero);

    for (const label celli : cells_)
    {
        const scalar x = mesh_.C()[celli].x() - at;
        const scalar y = mag(mesh_.C()[celli].y());
        if (y > 0.4*width_) continue;
        const point& at0 = mesh_.C()[celli];
        if
        (
            at0.x() > hullLow_.x() && at0.x() < hullHigh_.x()
         && at0.y() > hullLow_.y() && at0.y() < hullHigh_.y()
        ) continue;
        const scalar V = mesh_.V()[celli];
        const scalar w = V*min(rho[celli]/1000.0, scalar(1));
        if (mag(x) < 0.5*length_ - 1.1*reach)
        {
            water[0] += w; total[0] += V;
        }
        forAll(gates_, i)
        {
            const scalar s = x - gates_[i].x;
            const scalar a = mag(s);
            if (a > 1.1*reach && a < 1.4*reach)
            {
                const label k = 1 + 2*i + (s > 0);
                water[k] += w; total[k] += V;
            }
        }
    }
    // Discharge between the approach walls, on the pool side of each gate,
    // so sloshing in the chamber is not mistaken for flow through a gate
    for (const label celli : cells_)
    {
        const point& C = mesh_.C()[celli];
        if (mag(C.y()) > 0.5*width_) continue;
        forAll(gates_, i)
        {
            const scalar s = (C.x() - at - gates_[i].x)*sign(gates_[i].x);
            if (s > 1.05*reach && s < 1.3*reach)
            {
                slab[i] += mesh_.V()[celli];
                Q[i] += (U[celli].x() - velocity())*mesh_.V()[celli]
                    *min(rho[celli]/1000.0, scalar(1));
            }
        }
    }
    reduce(water, sumOp<scalarField>());
    reduce(total, sumOp<scalarField>());
    reduce(Q, sumOp<scalarField>());
    reduce(slab, sumOp<scalarField>());
    // Whole cells are counted, so divide by the length they really cover.
    const bool half = gMin(mesh_.points().component(vector::Y)()) > -SMALL;
    Q *= (half ? 0.5 : 1)*width_*(top - bed_)/(slab + VSMALL);

    if (Pstream::master())
    {
        const scalarField level(bed_ + (top - bed_)*water/(total + VSMALL));
        Ostream& os = file_();
        os << clock();
        forAll(gates_, i)
        {
            os << ' ' << gates_[i].open << ' ' << level[1 + 2*i] << ' '
                << level[2 + 2*i] << ' ' << Q[i];
        }
        os << ' ' << level[0] << endl;
    }
}
