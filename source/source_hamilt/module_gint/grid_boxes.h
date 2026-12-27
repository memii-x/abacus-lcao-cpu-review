#pragma once

#include <algorithm>
#include <array>
#include <limits>
#include <vector>

namespace ModuleGint
{
// Half-open coordinates, in either big grids or fine mesh points.
struct GridBox
{
    int lo[3];
    int hi[3];
    int length(int d) const { return std::max(0, hi[d] - lo[d]); }
    long long volume() const { return 1LL * length(0) * length(1) * length(2); }

    GridBox overlap(const GridBox& b) const
    {
        GridBox result;
        for (int d = 0; d < 3; ++d)
        {
            result.lo[d] = std::max(lo[d], b.lo[d]);
            result.hi[d] = std::min(hi[d], b.hi[d]);
        }
        return result;
    }

    int offset(int x, int y, int z) const
    {
        return ((x - lo[0]) * length(1) + y - lo[1]) * length(2) + (z - lo[2]);
    }

    // Contiguity is local to one end of the message. A contiguous strip
    // on the FFT owner can be strided on the integration owner.
    int contiguous_offset(const GridBox& other) const
    {
        const GridBox common = overlap(other);
        const long long count = common.volume();
        if (!count) { return -1; }
        const int begin = offset(common.lo[0], common.lo[1], common.lo[2]);
        const int last = offset(common.hi[0] - 1, common.hi[1] - 1, common.hi[2] - 1);
        return last - begin + 1 == count ? begin : -1;
    }

    // Local intersections never need a wire buffer. The two leading
    // dimensions can have different strides on the two sides.
    template <class Visit>
    void local_rows(const GridBox& other, Visit visit) const
    {
        const GridBox common = overlap(other);
        if (!common.volume()) { return; }
        for (int x = common.lo[0]; x < common.hi[0]; ++x)
        {
            for (int y = common.lo[1]; y < common.hi[1]; ++y)
            {
                const int first = offset(x, y, common.lo[2]);
                const int second = other.offset(x, y, common.lo[2]);
                visit(first, second, common.length(2));
            }
        }
    }

    // The same global intersection visits both layouts in wire order.
    template <class Visit>
    void rows(const GridBox& other, Visit visit) const
    {
        const GridBox common = overlap(other);
        if (!common.volume()) { return; }
        int wire = 0;
        for (int x = common.lo[0]; x < common.hi[0]; ++x)
        {
            for (int y = common.lo[1]; y < common.hi[1]; ++y)
            {
                const int first = offset(x, y, common.lo[2]);
                visit(first, wire, common.length(2));
                wire += common.length(2);
            }
        }
    }
};

// A single endpoint of an FFT <-> integration exchange. Both ranks see
// the same global support and use x/y/z wire order. Keep the rectangular
// transfer unless skipping empty blocks pays for both lists of row offsets.
class GridLink
{
  public:
    GridLink(const GridBox& local, const GridBox& peer, const std::vector<int>& widths,
             int ny, int nz, const int* scale)
    {
        const GridBox common = local.overlap(peer);
        count_ = static_cast<int>(common.volume());
        first_ = local.contiguous_offset(peer);
        if (!count_) { return; }

        const int bx = scale[0];
        const int by = scale[1];
        const int bz = scale[2];
        const int begin = common.lo[2] / bz;
        const int end = common.hi[2] / bz;
        int hits = 0;
        int spans = 0;
        for (int x = common.lo[0]; x < common.hi[0]; x += bx)
        {
            for (int y = common.lo[1]; y < common.hi[1]; y += by)
            {
                const int base = ((x / bx) * ny + y / by) * nz;
                for (int z = begin; z < end; ++z)
                {
                    if (widths[base + z])
                    {
                        ++hits;
                        if (z == begin || !widths[base + z - 1]) { ++spans; }
                    }
                }
            }
        }
        const int used = hits * bx * by * bz;
        const int rows = spans * bx * by;
        const std::size_t saved = (count_ - used) * sizeof(double);
        if (saved <= 2 * sizeof(Row) * rows) { return; }

        count_ = used;
        first_ = -1;
        rows_.reserve(rows);
        for (int x = common.lo[0]; x < common.hi[0]; ++x)
        {
            for (int y = common.lo[1]; y < common.hi[1]; ++y)
            {
                const int base = ((x / bx) * ny + y / by) * nz;
                int z = begin;
                while (z < end)
                {
                    if (!widths[base + z]) { ++z; continue; }
                    const int lo = z;
                    while (z < end && widths[base + z]) { ++z; }
                    const int offset = local.offset(x, y, lo * bz);
                    rows_.push_back({offset, (z - lo) * bz});
                }
            }
        }
    }

    int count() const { return count_; }
    int direct() const { return first_; }

    template <class Visit>
    void rows(const GridBox& local, const GridBox& peer, Visit visit) const
    {
        if (!count_) { return; }
        if (rows_.empty()) { local.rows(peer, visit); return; }
        int wire = 0;
        for (const auto& row : rows_)
        {
            visit(row.start, wire, row.length);
            wire += row.length;
        }
    }

  private:
    struct Row
    {
        int start;
        int length;
    };
    int count_;
    int first_;
    std::vector<Row> rows_;
};

// Only the two shortlisted shapes reach the costlier image and matrix
// inventory. The native candidate is the existing FFT layout.
struct GridPartition
{
    std::vector<GridBox> boxes;
    std::vector<int> columns;
};

// Local integration boxes. The FFT still owns its original z slabs.
// A summed volume table makes each trial cut independent of the mesh volume.
class GridCuts
{
  public:
    GridCuts(int nx, int ny, int nz, const std::vector<int>& widths)
        : domain_{{0, 0, 0}, {nx, ny, nz}}, sy_(ny + 1), sz_(nz + 1),
          sums_((std::size_t(nx) + 1) * sy_ * sz_, 0.0)
    {
        std::size_t i = 0;
        for (int x = 1; x <= nx; ++x)
        {
            for (int y = 1; y <= ny; ++y)
            {
                double line = 0.0;
                for (int z = 1; z <= nz; ++z)
                {
                    const double w = widths[i++];
                    line += w * w;
                    sums_[index(x, y, z)] = line + at(x - 1, y, z) + at(x, y - 1, z) - at(x - 1, y - 1, z);
                }
            }
        }
    }

    void propose(int ranks, std::vector<GridBox>& fft, GridPartition& rect, GridPartition& split) const
    {
        rect = GridPartition();
        split = GridPartition();
        plan(ranks, fft, rect.boxes);
        if (!split_boundary(fft, split.boxes, split.columns))
        {
            split = GridPartition();
            return;
        }
        if (rect.boxes.empty()) { return; }
        // A boundary can land exactly between two whole z planes. Compare
        // boxes by owner, not just by total volume or maximum load.
        for (int r = 0; r < ranks; ++r)
        {
            if (split.columns[r] % domain_.hi[0]) { return; }
            const auto& a = rect.boxes[r];
            const auto& b = split.boxes[r];
            if (a.volume() != b.volume() || a.overlap(b).volume() != a.volume()) { return; }
        }
        split = GridPartition();
    }

    // Split work in proportion to the number of owners on either side.
    bool plan(int ranks, std::vector<GridBox>& fft, std::vector<GridBox>& grid) const
    {
        fft.clear();
        grid.clear();
        const int nz = domain_.hi[2];
        if (ranks < 2 || nz < ranks) { return false; }
        fft.assign(ranks, domain_);
        double peak = 0.0;
        const auto first = [=](int r) { return r * (nz / ranks) + std::min(r, nz % ranks); };
        for (int r = 0; r < ranks; ++r)
        {
            fft[r].lo[2] = first(r);
            fft[r].hi[2] = first(r+1);
            peak = std::max(peak, cost(fft[r]));
        }
        if (!peak) { return false; }
        GridBox active = domain_;
        // Only the integration mesh can omit outer planes with no support.
        // The FFT keeps all points, including vacuum, on its original slabs.
        for (int d = 0; d < 3; ++d)
        {
            while (!cost(slice(active, d, active.lo[d] + 1, true))) { ++active.lo[d]; }
            while (!cost(slice(active, d, active.hi[d] - 1, false))) { --active.hi[d]; }
        }
        double best = -std::numeric_limits<double>::infinity();
        double limit = peak;
        long long retained = -1;
        std::vector<GridBox> boxes(ranks);
        std::vector<GridBox> ordered(ranks);
        for (int d = 2; d >= 0; --d)
        {
            for (int k = active.lo[d] + 1; k < active.hi[d]; ++k)
            {
                const int half = ranks / 2;
                const auto left = slice(active, d, k, true);
                const auto right = slice(active, d, k, false);
                if (cost(left) > limit * half || cost(right) > limit * (ranks - half)) { continue; }
                const double a = split(left, boxes.data(), half);
                const double b = split(right, boxes.data() + half, ranks - half);
                if (!a || !b || std::max(a, b) >= limit) { continue; }
                // A lower peak can still lose to a nearby slab boundary.
                // Compare the gain after matching owners, before discarding
                // any competing cut that can move fewer points.
                const auto kept = assign(fft, boxes, ordered);
                const double gain = savings(fft, ordered);
                if (gain < best || (gain == best && kept <= retained)) { continue; }
                if (std::max(a, b) + 2.0 * total_volume(ordered) / ranks >= peak) { continue; }
                grid = ordered;
                retained = kept;
                best = gain;
                limit = peak - std::max(0.0, best);
            }
        }
        return retained >= 0;
    }

    // A whole plane can be too coarse, e.g. with an odd number of
    // equally expensive planes. Keep the z order and split a boundary
    // plane into columns of y blocks even when a rectangle is feasible.
    // Storage may overlap on that plane. The work intervals never overlap.
    bool split_boundary(const std::vector<GridBox>& fft, std::vector<GridBox>& grid,
                        std::vector<int>& ends) const
    {
        grid.clear();
        ends.clear();
        const int ranks = static_cast<int>(fft.size());
        const int nx = domain_.hi[0];
        const int nz = domain_.hi[2];
        if (ranks < 2 || nx < 2 || nz < ranks) { return false; }
        const double total = cost(domain_);
        double peak = 0.0;
        for (const auto& box : fft) { peak = std::max(peak, cost(box)); }
        if (peak * ranks <= total) { return false; }

        const int columns = nx * nz;
        std::vector<double> prefix(columns + 1);
        for (int z = 0; z < nz; ++z)
        {
            for (int x = 0; x < nx; ++x)
            {
                const int index = z * nx + x;
                const GridBox column = {{x, 0, z}, {x + 1, domain_.hi[1], z + 1}};
                prefix[index + 1] = prefix[index] + cost(column);
            }
        }
        grid.assign(ranks, domain_);
        ends.assign(ranks + 1, 0);
        ends.back() = columns;
        double after = 0.0;
        for (int r = 0; r < ranks; ++r)
        {
            if (r + 1 < ranks)
            {
                const double target = total * (r + 1) / ranks;
                const auto upper = std::lower_bound(prefix.begin(), prefix.end(), target);
                if (upper == prefix.end() || upper == prefix.begin()) { return false; }
                const int high = static_cast<int>(upper - prefix.begin());
                const bool nearer = target - prefix[high - 1] < prefix[high] - target;
                ends[r + 1] = nearer ? high - 1 : high;
            }
            const double load = prefix[ends[r + 1]] - prefix[ends[r]];
            if (load <= 0.0 || load >= peak) { return false; }
            after = std::max(after, load);
            grid[r].lo[2] = ends[r] / nx;
            grid[r].hi[2] = (ends[r + 1] - 1) / nx + 1;
        }
        // Only a lower bound for clearing the local density. Exact transfer
        // volumes (including shared planes) come from the real links.
        return peak - after > 2.0 * total_volume(grid) / ranks;
    }

    // Cheap preference between rectangular seeds, before the matrix shape
    // is known. A negative preference does not veto the final comparison.
    bool worth_exchange(const std::vector<GridBox>& fft, const std::vector<GridBox>& grid) const
    {
        return !fft.empty() && grid.size() == fft.size() && savings(fft, grid) > 0.0;
    }

  private:
    static double total_volume(const std::vector<GridBox>& grid)
    {
        double total = 0;
        for (const auto& box : grid) { total += box.volume(); }
        return total;
    }

    double savings(const std::vector<GridBox>& fft, const std::vector<GridBox>& grid) const
    {
        double after = 0.0;
        for (const auto& box : grid) { after = std::max(after, cost(box)); }

        GridBox active = grid.front();
        for (const auto& box : grid)
        {
            for (int d = 0; d < 3; ++d)
            {
                active.lo[d] = std::min(active.lo[d], box.lo[d]);
                active.hi[d] = std::max(active.hi[d], box.hi[d]);
            }
        }
        double before = 0.0;
        double traffic = 0.0;
        double packed = 0.0;
        double remote = 0.0;
        for (std::size_t r = 0; r < fft.size(); ++r)
        {
            before = std::max(before, cost(fft[r]));
            const double send = fft[r].overlap(active).volume();
            const double receive = grid[r].volume();
            const double local = fft[r].overlap(grid[r]).volume();
            const double volume = send + receive;
            const double wire = volume - 2.0 * local;
            packed = std::max(packed, volume);
            remote = std::max(remote, wire);
            traffic = std::max(traffic, volume + wire);
        }
        if (!(before > after && after > 0.0 && packed > 0.0)) { return 0.0; }
        // Width squared estimates pair work. Charge one read and one write
        // per copy, in scalar operations per tile point. Keep the old 15%
        // allowance for fully remote work, scaled by the busy link fraction.
        // This is a scheduling heuristic, not a prediction of elapsed time.
        const double copy_floor = 2.0 * traffic;
        const double link_cost = 0.15 * before * remote / packed;
        return before - after - std::max(copy_floor, link_cost);
    }

    GridBox domain_;
    std::size_t sy_;
    std::size_t sz_;
    std::vector<double> sums_;

    double split(const GridBox& box, GridBox* out, int count) const
    {
        if (count == 1)
        {
            *out = box;
            return cost(box);
        }
        GridBox left, right;
        if (!weighted_cut(box, left, right, count)) { return 0.0; }
        const double a = split(left, out, count/2);
        const double b = split(right, out + count/2, count - count/2);
        return a && b ? std::max(a,b) : 0.0;
    }

    // Hungarian assignment with negative retained volume as the cost.
    // Search one augmenting path per FFT owner. The old subset table needed
    // 2^ranks entries and a mask wide enough to represent the entire pool.
    static long long assign(const std::vector<GridBox>& fft, const std::vector<GridBox>& boxes,
                            std::vector<GridBox>& ordered)
    {
        const int ranks = static_cast<int>(fft.size());
        const auto infinity = std::numeric_limits<long long>::max();
        // Index zero is the temporary root. Boxes and owners are one-based.
        std::vector<long long> row(ranks + 1);
        std::vector<long long> col(ranks + 1);
        std::vector<long long> gap(ranks + 1);
        std::vector<int> matched(ranks + 1);
        std::vector<int> previous(ranks + 1);
        std::vector<char> used(ranks + 1);
        for (int owner = 1; owner <= ranks; ++owner)
        {
            std::fill(gap.begin(), gap.end(), infinity);
            std::fill(used.begin(), used.end(), 0);
            matched[0] = owner;
            int box = 0;
            do
            {
                used[box] = 1;
                const int r = matched[box];
                int next = 0;
                long long step = infinity;
                for (int j = 1; j <= ranks; ++j)
                {
                    if (used[j]) { continue; }
                    const long long cost = -fft[r - 1].overlap(boxes[j - 1]).volume();
                    const long long delta = cost - row[r] - col[j];
                    if (delta < gap[j])
                    {
                        gap[j] = delta;
                        previous[j] = box;
                    }
                    if (gap[j] < step)
                    {
                        step = gap[j];
                        next = j;
                    }
                }
                for (int j = 0; j <= ranks; ++j)
                {
                    if (used[j])
                    {
                        row[matched[j]] += step;
                        col[j] -= step;
                    }
                    else { gap[j] -= step; }
                }
                box = next;
            } while (matched[box]);
            do
            {
                const int from = previous[box];
                matched[box] = matched[from];
                box = from;
            } while (box);
        }
        long long retained = 0;
        for (int j = 1; j <= ranks; ++j)
        {
            const int r = matched[j] - 1;
            ordered[r] = boxes[j - 1];
            retained += fft[r].overlap(ordered[r]).volume();
        }
        return retained;
    }

    std::size_t index(int x, int y, int z) const { return (x * sy_ + y) * sz_ + z; }
    double at(int x, int y, int z) const { return sums_[index(x, y, z)]; }
    double cost(const GridBox& box) const
    {
        const auto plane = [&](int z) {
            return at(box.hi[0], box.hi[1], z) - at(box.hi[0], box.lo[1], z)
                 - at(box.lo[0], box.hi[1], z) + at(box.lo[0], box.lo[1], z);
        };
        return plane(box.hi[2]) - plane(box.lo[2]);
    }

    static GridBox slice(GridBox box, int d, int k, bool left)
    {
        if (left) { box.hi[d] = k; }
        else { box.lo[d] = k; }
        return box;
    }

    double weighted_cut(const GridBox& box, GridBox& left, GridBox& right, int parts) const
    {
        const double total = cost(box);
        const int first = parts / 2;
        const int second = parts - first;
        double best = total;
        double largest = 0.0;
        for (int d = 2; d >= 0; --d)
        {
            for (int k = box.lo[d] + 1; k < box.hi[d]; ++k)
            {
                const GridBox part = slice(box, d, k, true);
                const double w = cost(part);
                if (w <= 0.0 || w >= total) { continue; }
                const double peak = std::max(w / first, (total - w) / second);
                if (peak >= best) { continue; }
                best = peak;
                largest = std::max(w, total - w);
                left = part;
                right = slice(box, d, k, false);
            }
        }
        return largest;
    }
};
} // namespace ModuleGint
