#include "michi2/michi2.hpp"

#include <algorithm>
#include <cmath>

namespace michi2 {

std::vector<double> natural_spline(const std::vector<double>& x, const std::vector<double>& y,
                                   const std::vector<double>& at) {
    const size_t n = x.size() - 1;  // the number of intervals
    if (x.size() < 2 || y.size() != x.size()) throw Error("natural_spline: x and y need the same length, at least 2");
    std::vector<double> h(n);
    for (size_t i = 0; i < n; ++i) {
        h[i] = x[i + 1] - x[i];
        if (!(h[i] > 0.0)) throw Error("natural_spline: x is not strictly increasing");
    }
    // Natural cubic spline (Burden & Faires, Algorithm 3.4).
    std::vector<double> alpha(n, 0.0), l(n + 1, 1.0), mu(n + 1, 0.0), z(n + 1, 0.0);
    for (size_t i = 1; i < n; ++i) {
        alpha[i] = 3.0 / h[i] * (y[i + 1] - y[i]) - 3.0 / h[i - 1] * (y[i] - y[i - 1]);
    }
    for (size_t i = 1; i < n; ++i) {
        l[i] = 2.0 * (x[i + 1] - x[i - 1]) - h[i - 1] * mu[i - 1];
        mu[i] = h[i] / l[i];
        z[i] = (alpha[i] - h[i - 1] * z[i - 1]) / l[i];
    }
    std::vector<double> a(y), b(n), c(n + 1, 0.0), d(n);
    for (size_t j = n; j-- > 0;) {
        c[j] = z[j] - mu[j] * c[j + 1];
        b[j] = (a[j + 1] - a[j]) / h[j] - h[j] * (c[j + 1] + 2.0 * c[j]) / 3.0;
        d[j] = (c[j + 1] - c[j]) / (3.0 * h[j]);
    }

    std::vector<double> out(at.size(), 0.0);
    for (size_t k = 0; k < at.size(); ++k) {
        if (at[k] < x.front() || at[k] > x[n]) continue;
        size_t i = size_t(std::upper_bound(x.begin(), x.end(), at[k]) - x.begin());
        i = i > 0 ? i - 1 : 0;                        // the interval that holds at[k]
        if (i > n - 1) i = n - 1;
        const double dx = at[k] - x[i];
        out[k] = a[i] + b[i] * dx + c[i] * dx * dx + d[i] * dx * dx * dx;
    }
    return out;
}

std::vector<Channel> make_channels(const Library& library, const Observation& obs, double xnorm,
                                   const std::vector<const FilterCurve*>& filters) {
    if (library.x.empty()) throw Error(library.path + ": the library has an empty grid");
    std::vector<Channel> channels;
    channels.reserve(obs.x.size());
    for (size_t k = 0; k < obs.x.size(); ++k) {
        Channel channel;
        const double x_rest = obs.x[k] * xnorm;  // the observed x in the frame of the grid
        if (x_rest >= library.xmin && x_rest <= library.xmax) {
            // the grid point at x_rest or just left of it, in increasing order
            long p = long(std::upper_bound(library.order.begin(), library.order.end(), x_rest,
                                            [&](double value, long index) { return value < library.x[size_t(index)]; }) -
                            library.order.begin()) - 1;
            p = std::max(0L, std::min(p, library.nchan - 1));
            const long j = library.order[size_t(p)];
            channel.kind = Channel::Kind::Point;
            channel.j0 = j;
            // v05 compares the grid point with the observed x itself, not with x_rest
            const bool exact = std::fabs(library.x[size_t(j)] - obs.x[k]) < std::fabs(obs.x[k]) * 1e-6;
            if (!exact && p + 1 < library.nchan) {
                channel.j1 = library.order[size_t(p + 1)];
                const double left = x_rest - library.x[size_t(j)];
                const double right = library.x[size_t(channel.j1)] - x_rest;
                channel.w0 = right / (left + right);
                channel.w1 = left / (left + right);
            } else {
                channel.w0 = 1.0;
            }

            const FilterCurve* curve = k < filters.size() ? filters[k] : nullptr;
            if (curve && curve->x.size() >= 2) {
                std::vector<double> curve_x(curve->x.size());
                for (size_t i = 0; i < curve_x.size(); ++i) curve_x[i] = curve->x[i] * xnorm;
                if (library.x.front() < curve_x.back() && library.x.back() > curve_x.front()) {
                    const std::vector<double> response = natural_spline(curve_x, curve->y, library.x);
                    Channel filtered;
                    filtered.kind = Channel::Kind::Filter;
                    filtered.filtered = true;
                    filtered.weight.assign(size_t(library.nchan), 0.0);
                    for (long i = 0; i < library.nchan; ++i) {
                        if (library.x[size_t(i)] >= curve_x.front() && library.x[size_t(i)] <= curve_x.back()) {
                            filtered.weight[size_t(i)] = response[size_t(i)];
                        }
                    }
                    double total = 0.0;
                    for (double w : filtered.weight) total += w;
                    channel = total > 0.0 ? filtered : Channel{};  // no response over the grid: the value is 0
                }
            }
        }
        channels.push_back(std::move(channel));
    }
    return channels;
}

double channel_value(const Channel& channel, const double* y) {
    switch (channel.kind) {
        case Channel::Kind::Point:
            return channel.w1 == 0.0 ? y[channel.j0] : y[channel.j0] * channel.w0 + y[channel.j1] * channel.w1;
        case Channel::Kind::Filter: {
            double top = 0.0, bottom = 0.0;
            for (size_t i = 0; i < channel.weight.size(); ++i) {
                if (channel.weight[i] != 0.0) {
                    top += y[i] * channel.weight[i];
                    bottom += channel.weight[i];
                }
            }
            return top / bottom;
        }
        default:
            return 0.0;
    }
}

std::vector<double> channel_matrix(const Library& library, const std::vector<Channel>& channels) {
    std::vector<double> matrix(size_t(library.ntpl) * channels.size(), 0.0);
    for (long t = 0; t < library.ntpl; ++t) {
        const double* y = library.row(t);
        for (size_t k = 0; k < channels.size(); ++k) matrix[size_t(t) * channels.size() + k] = channel_value(channels[k], y);
    }
    return matrix;
}

}  // namespace michi2
