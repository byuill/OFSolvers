// Vessel speed over time and the distance it covers. GPL-3.0-or-later.
// Entries (time speed); speed changes evenly between them and holds outside.
#ifndef speedTable_H
#define speedTable_H

#include "dictionary.H"
#include "Tuple2.H"
#include "List.H"

namespace Foam
{

class speedTable
{
    List<Tuple2<scalar, scalar>> t_;

public:

    //- Reads `speeds`, or a steady value when there is none
    speedTable(const dictionary& dict, const scalar steady)
    {
        if (dict.found("speeds")) dict.readEntry("speeds", t_);
        if (t_.empty()) t_.setSize(1, Tuple2<scalar, scalar>(0, steady));
        for (label i = 1; i < t_.size(); ++i)
            if (t_[i].first() <= t_[i-1].first())
                FatalIOErrorInFunction(dict) << "speeds need rising times" << exit(FatalIOError);
    }

    scalar speed(const scalar t) const
    {
        if (t <= t_.first().first()) return t_.first().second();
        for (label i = 1; i < t_.size(); ++i)
            if (t < t_[i].first())
            {
                const scalar r = (t - t_[i-1].first())/(t_[i].first() - t_[i-1].first());
                return (1 - r)*t_[i-1].second() + r*t_[i].second();
            }
        return t_.last().second();
    }

    //- From time zero
    scalar distance(const scalar t) const
    {
        scalar sum = 0, at = 0;
        for (label i = 0; i < t_.size() && at < t; ++i)
        {
            const scalar next = min(max(t_[i].first(), scalar(0)), t);
            sum += 0.5*(speed(at) + speed(next))*(next - at);
            at = next;
        }
        return sum + speed(t)*max(t - at, scalar(0));
    }
};

}
#endif
