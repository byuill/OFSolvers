// Water level of a pool at an open end, steady or changing with time. GPL-3.0-or-later.
//   level 0.5; changes ((0 0) (3600 0.2));   // (seconds, metres above `level`)
#ifndef poolLevel_H
#define poolLevel_H

#include "speedTable.H"
#include "fvPatch.H"
#include "volFields.H"

namespace Foam
{

class poolLevel
{
    scalar level_;
    List<Tuple2<scalar, scalar>> changes_;

public:

    poolLevel() : level_(0) {}

    poolLevel(const dictionary& dict)
    :
        level_(readScalar(dict.lookup("level")))
    {
        if (dict.found("changes")) dict.readEntry("changes", changes_);
        for (label i = 1; i < changes_.size(); ++i)
            if (changes_[i].first() <= changes_[i-1].first())
                FatalIOErrorInFunction(dict) << "changes need rising times" << exit(FatalIOError);
    }

    scalar at(const scalar t) const
    {
        return changes_.empty() ? level_ : level_ + interpolate(t);
    }

    scalar interpolate(const scalar t) const
    {
        if (t <= changes_.first().first()) return changes_.first().second();
        for (label i = 1; i < changes_.size(); ++i)
            if (t < changes_[i].first())
            {
                const scalar r = (t - changes_[i-1].first())/(changes_[i].first() - changes_[i-1].first());
                return (1 - r)*changes_[i-1].second() + r*changes_[i].second();
            }
        return changes_.last().second();
    }

    //- Lowest and highest z of each face
    static void heights(const fvPatch& p, scalarField& low, scalarField& high)
    {
        const polyPatch& pp = p.patch();
        const pointField& points = pp.boundaryMesh().mesh().points();
        low.setSize(pp.size(), GREAT); high.setSize(pp.size(), -GREAT);
        forAll(pp, i)
            for (const label pointi : pp[i])
            {
                low[i] = min(low[i], points[pointi].z());
                high[i] = max(high[i], points[pointi].z());
            }
    }

    //- Wetted share of each face
    static tmp<scalarField> wetted(const scalar level, const scalarField& low, const scalarField& high)
    {
        tmp<scalarField> t(new scalarField(low.size()));
        forAll(low, i)
        {
            const scalar share = (level - low[i])/max(high[i] - low[i], SMALL);
            // No sliver of water or air from round-off when the level is on a mesh line
            t.ref()[i] = share < 1e-4 ? 0 : share > 1 - 1e-4 ? 1 : share;
        }
        return t;
    }

    void write(Ostream& os) const
    {
        os.writeEntry("level", level_);
        if (changes_.size()) os.writeEntry("changes", changes_);
    }
};

}
#endif
