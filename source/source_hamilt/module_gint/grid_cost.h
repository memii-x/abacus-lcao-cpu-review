#ifndef MODULE_GINT_GRID_COST_H
#define MODULE_GINT_GRID_COST_H

#include <vector>

namespace ModuleGint
{
// Temporary counters for one geometry only. Matrix sizes count distinct
// ordered (atom i, atom j, signed translation) blocks on each grid owner.
struct GridLoad
{
    double products = 0;
    double calls = 0;
    double orbitals = 0;
    double elements = 0;
    double indices = 0;
    double copies = 0;
    double wire = 0;
    double peers = 0;
};

// Estimate contraction rows without forming grid products or a pair table.
class GridSpans
{
  public:
    explicit GridSpans(int rows);
    void add(int width, int first, int past);
    void finish(GridLoad& load);

  private:
    std::vector<int> delta_;
    int images_ = 0;
    int width_ = 0;
    double self_ = 0;
};

// One work unit is one multiply-add. These are relative costs, not seconds.
// All limits include the matrix conversion and grid exchange costs.
struct GridCost
{
    double arithmetic = 0;
    double dispatch = 0;
    double matrix = 0;
    double exchange = 0;
    double streaming = 0;
    double peak_elements = 0;
    double total_elements = 0;
    double sent_received = 0;

    void add(const GridLoad& load, int ranks, int workers, bool spinor);
    double difference(const GridCost& native) const;

  private:
    double products_ = 0;
    double calls_ = 0;
    double busiest_ = 0;
    double peak_orbitals_ = 0;
    double peak_matrix_ = 0;
    double total_matrix_ = 0;
    double total_exchange_ = 0;
};
} // namespace ModuleGint
#endif
