// Bed and bank inventory fixed to the ground. GPL-3.0-or-later.
//
// In a vessel-fixed run the bed travels through the mesh at `bedVelocity`
// (along x), so what one mesh face erodes belongs to many ground points. The
// ledger keeps the net gain of the ground itself, on rows of faces that share
// y and z, and shares each face's exchange between the two nearest ground
// points along x. Mass is conserved exactly. It also serves a still bed.
//
// Files: postProcessing/bed/<start>/<patch>.rows (y, z, face area per metre of
// canal), <patch>.series (time, net kg per row), <patch>_<time>.map (net kg/m2
// of bank or bed face; one line per ground x, first column x).
#ifndef bedLedger_H
#define bedLedger_H

#include "fvCFD.H"
#include "OFstream.H"
#include "DynamicList.H"
#include "speedTable.H"

namespace Foam
{

class bedLedger
{
    const fvMesh& mesh_;
    const labelList& patches_;
    scalar dx_, x0_, start_, length_;
    speedTable speed_;                  // vessel speed; the ground moves the other way
    label nx_, interval_, steps_;
    fileName folder_;

    List<List<vector>> rows_;           // y, z, area per metre
    List<labelList> rowOf_;             // face -> row
    scalarList first_;                  // starting inventory, kg/m2
    List<scalarField> net_;             // kg/m2, nx*row + i
    PtrList<OFstream> series_;

    //- Ground position of a mesh point, as a lower index and a weight
    void locate(const scalar x, label& i, scalar& w) const
    {
        const scalar ground =
            x + speed_.distance(mesh_.time().value() - start_);
        const scalar s = (ground - x0_)/dx_ - 0.5;
        i = min(max(label(floor(s)), label(0)), nx_ - 2);
        w = min(max(s - i, scalar(0)), scalar(1));
    }

public:

    bedLedger
    (
        const dictionary& dict,
        const fvMesh& mesh,
        const labelList& patches,
        const volScalarField& Mbed
    )
    :
        mesh_(mesh),
        patches_(patches),
        speed_(dict, -vector(dict.lookup("bedVelocity")).x()),
        steps_(0),
        rows_(patches.size()),
        rowOf_(patches.size()),
        first_(patches.size()),
        net_(patches.size()),
        series_(patches.size())
    {
        const vector v(dict.lookup("bedVelocity"));
        if (mag(v.y()) + mag(v.z()) > SMALL)
            FatalErrorInFunction << "bedVelocity must lie along x" << exit(FatalError);
        start_ = mesh.time().value();
        interval_ = dict.lookupOrDefault<label>("ledgerInterval", 20);
        const scalarField x(mesh.points().component(vector::X));
        x0_ = gMin(x);
        const scalar x1 = gMax(x);
        length_ = x1 - x0_;
        dx_ = readScalar(dict.lookup("ledgerSpacing"));
        const scalar travel =
            speed_.distance(mesh.time().endTime().value() - start_);
        const scalar low = x0_ + min(travel, scalar(0));
        const scalar high = x1 + max(travel, scalar(0));
        if (!(dx_ > 0) || (high - low)/dx_ > 1e6)
            FatalErrorInFunction << "Check ledgerSpacing" << exit(FatalError);
        x0_ = low;
        nx_ = max(label(ceil((high - low)/dx_ - 1e-6)), label(2));

        folder_ = mesh.time().globalPath()/"postProcessing"/"bed"/mesh.time().timeName();
        if (Pstream::master()) mkDir(folder_);

        forAll(patches, p)
        {
            const fvPatch& patch = mesh.boundary()[patches[p]];
            const vectorField& Cf = patch.Cf();
            const scalarField& A = patch.magSf();

            // Rows from every processor
            List<List<vector>> found(Pstream::nProcs());
            // Meshing around a hull can nudge faces slightly, so faces join a
            // row within 30% of their width across the canal.
            const pointField& points = patch.patch().localPoints();
            const faceList& faces = patch.patch().localFaces();
            DynamicList<vector> mine;
            rowOf_[p].setSize(Cf.size());
            forAll(Cf, f)
            {
                scalar a = GREAT, b = -GREAT;
                for (const label q : faces[f])
                { a = min(a, points[q].x()); b = max(b, points[q].x()); }
                const scalar width = A[f]/max(b - a, SMALL);
                label at = -1;
                forAll(mine, k)
                    if (mag(mine[k].x()-Cf[f].y()) + mag(mine[k].y()-Cf[f].z()) < 0.3*width) { at = k; break; }
                if (at < 0) mine.append(vector(Cf[f].y(), Cf[f].z(), width));
            }
            found[Pstream::myProcNo()] = mine;
            Pstream::gatherList(found);
            Pstream::scatterList(found);
            DynamicList<vector> all;
            for (const List<vector>& part : found)
                for (const vector& row : part)
                {
                    bool have = false;
                    for (const vector& k : all)
                        have = have || mag(k.x()-row.x()) + mag(k.y()-row.y()) < 0.3*row.z();
                    if (!have) all.append(row);
                }
            if (all.size() > 5000)
                FatalErrorInFunction << "Bed patch " << patch.name()
                    << " is not made of straight rows of faces along x" << exit(FatalError);
            rows_[p] = all;
            Foam::sort(rows_[p], [](const vector& a, const vector& b)
                { return a.x() < b.x() - 1e-6 || (a.x() < b.x() + 1e-6 && a.y() < b.y()); });
            scalarField area(rows_[p].size(), Zero);
            forAll(Cf, f)
            {
                scalar best = GREAT;
                forAll(rows_[p], k)
                {
                    const scalar d = mag(rows_[p][k].x()-Cf[f].y()) + mag(rows_[p][k].y()-Cf[f].z());
                    if (d < best) { best = d; rowOf_[p][f] = k; }
                }
                area[rowOf_[p][f]] += A[f];
            }
            reduce(area, sumOp<scalarField>());
            forAll(area, k) rows_[p][k].z() = area[k]/length_;

            const scalarField& M = Mbed.boundaryField()[patches[p]];
            first_[p] = gSum(M*A)/gSum(A);
            if (gMax(mag(M - first_[p])) > 1e-6*max(first_[p], scalar(1)))
                FatalErrorInFunction << "The ground ledger needs a uniform starting inventory" << exit(FatalError);
            net_[p].setSize(nx_*rows_[p].size(), Zero);

            if (Pstream::master())
            {
                OFstream os(folder_/(patch.name() + ".rows"));
                os << "# y z face_area_per_metre" << nl;
                for (const vector& k : rows_[p])
                    os << k.x() << ' ' << k.y() << ' ' << k.z() << nl;
                series_.set(p, new OFstream(folder_/(patch.name() + ".series")));
                series_[p] << "# time, net kg gained by each row" << endl;
            }
        }
    }

    //- Inventory open to erosion at each mesh face. The lesser of the two
    //  ground points, so neither can be overdrawn.
    void available(volScalarField& Mbed) const
    {
        forAll(patches_, p)
        {
            const vectorField& Cf = mesh_.boundary()[patches_[p]].Cf();
            scalarField& M = Mbed.boundaryFieldRef()[patches_[p]];
            forAll(M, f)
            {
                label i; scalar w;
                locate(Cf[f].x(), i, w);
                const label at = nx_*rowOf_[p][f] + i;
                const scalar least =
                    w < SMALL ? net_[p][at]
                  : w > 1 - SMALL ? net_[p][at+1]
                  : min(net_[p][at], net_[p][at+1]);
                M[f] = max(first_[p] + least, scalar(0));
            }
        }
    }

    void add(const surfaceScalarField& flux, const scalar dt)
    {
        ++steps_;
        forAll(patches_, p)
        {
            const vectorField& Cf = mesh_.boundary()[patches_[p]].Cf();
            const scalarField& q = flux.boundaryField()[patches_[p]];
            scalarField gain(net_[p].size(), Zero);
            forAll(q, f)
            {
                label i; scalar w;
                locate(Cf[f].x(), i, w);
                const label row = rowOf_[p][f];
                const scalar mass = dt*q[f]/(rows_[p][row].z()*dx_);
                gain[nx_*row + i] += (1 - w)*mass;
                gain[nx_*row + i + 1] += w*mass;
            }
            reduce(gain, sumOp<scalarField>());
            net_[p] += gain;

            if (Pstream::master() && steps_ % interval_ == 0)
            {
                Ostream& os = series_[p];
                os << mesh_.time().value() - start_;
                forAll(rows_[p], row)
                {
                    scalar sum = 0;
                    for (label i = 0; i < nx_; ++i) sum += net_[p][nx_*row + i];
                    os << ' ' << sum*rows_[p][row].z()*dx_;
                }
                os << endl;
            }
        }
        if (Pstream::master() && mesh_.time().writeTime()) write();
    }

    void write() const
    {
        forAll(patches_, p)
        {
            OFstream os
            (
                folder_/(mesh_.boundary()[patches_[p]].name() + "_"
              + mesh_.time().timeName() + ".map")
            );
            os.precision(8);
            for (label i = 0; i < nx_; ++i)
            {
                os << x0_ + (i + 0.5)*dx_;
                forAll(rows_[p], row) os << ' ' << net_[p][nx_*row + i];
                os << nl;
            }
        }
    }

    //- Grains rolling along the bed: `q` is the load at each mesh face,
    //  kg/m/s. Moves mass between neighbouring ground cells, taking from the
    //  upstream one and never more than it holds. Sideways it also runs
    //  downhill, by `slope` times the load times the bed slope.
    void roll(const label p, const vectorField& q, const scalar dt, const scalar slope)
    {
        const List<vector>& rows = rows_[p];
        const vectorField& Cf = mesh_.boundary()[patches_[p]].Cf();
        const scalarField& A = mesh_.boundary()[patches_[p]].magSf();
        const label n = net_[p].size();
        vectorField sum(n, Zero);
        scalarField weight(n, Zero);
        forAll(q, f)
        {
            label i; scalar w;
            locate(Cf[f].x(), i, w);
            const label at = nx_*rowOf_[p][f] + i;
            sum[at] += (1 - w)*A[f]*q[f]; weight[at] += (1 - w)*A[f];
            sum[at+1] += w*A[f]*q[f]; weight[at+1] += w*A[f];
        }
        reduce(sum, sumOp<vectorField>());
        reduce(weight, sumOp<scalarField>());
        const scalar least = 0.2*gMax(weight);
        forAll(sum, k) sum[k] = weight[k] > least ? sum[k]/weight[k] : vector::zero;

        scalarField& net = net_[p];
        const scalarField before(net);
        auto shift = [&](const label a, const label b, const scalar areaA, const scalar areaB, scalar mass)
        {
            // From a to b when positive. A quarter each way keeps every cell in stock.
            const label donor = mass > 0 ? a : b;
            const scalar held = max(first_[p] + before[donor], scalar(0))*(mass > 0 ? areaA : areaB);
            mass = sign(mass)*min(mag(mass), 0.25*held);
            net[a] -= mass/areaA; net[b] += mass/areaB;
        };
        forAll(rows, r)
        {
            const scalar area = rows[r].z()*dx_;
            for (label i = 0; i < nx_; ++i)
            {
                const label k = nx_*r + i;
                if (weight[k] <= least) continue;
                if (i + 1 < nx_ && weight[k+1] > least)
                {
                    const scalar mean = 0.5*(sum[k].x() + sum[k+1].x());
                    shift(k, k + 1, area, area, (mean > 0 ? sum[k].x() : sum[k+1].x())*rows[r].z()*dt);
                }
                if (r + 1 < rows.size() && weight[k+nx_] > least)
                {
                    const label b = k + nx_;
                    const scalar mean = 0.5*(sum[k].y() + sum[b].y());
                    const scalar tilt = (rows[r+1].y() - rows[r].y())/max(rows[r+1].x() - rows[r].x(), SMALL);
                    const scalar load = 0.5*(mag(sum[k]) + mag(sum[b]));
                    shift(k, b, area, rows[r+1].z()*dx_, ((mean > 0 ? sum[k].y() : sum[b].y()) - slope*load*tilt)*dx_*dt);
                }
            }
        }
    }

    //- Mass held, kg, over all the ground in the ledger
    scalar total() const
    {
        scalar sum = 0;
        forAll(patches_, p)
            forAll(rows_[p], row)
                for (label i = 0; i < nx_; ++i)
                    sum += (first_[p] + net_[p][nx_*row + i])*rows_[p][row].z()*dx_;
        return sum;
    }
};

}
#endif
