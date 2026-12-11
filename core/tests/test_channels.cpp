// Mapping observation points onto the library grid with the rule of michi2 v05,
// filter curves, and the spline.

#include "michi2/michi2.hpp"

#include "check.hpp"

#include <cmath>
#include <sstream>
#include <string>
#include <vector>

using namespace michi2;

namespace {

Library grid(std::vector<double> x) {
    Library lib;
    lib.path = "grid";
    lib.nchan = long(x.size());
    lib.x = std::move(x);
    for (long i = 0; i < lib.nchan; ++i) lib.order.push_back(i);  // the test grids are sorted
    lib.xmin = lib.x.front();
    lib.xmax = lib.x.back();
    return lib;
}

Observation points(std::vector<double> x) {
    Observation obs;
    obs.x = std::move(x);
    obs.y.assign(obs.x.size(), 1.0);
    obs.yerr.assign(obs.x.size(), 1.0);
    return obs;
}

std::vector<double> values(const std::vector<Channel>& channels, const std::vector<double>& y) {
    std::vector<double> out;
    for (const Channel& channel : channels) out.push_back(channel_value(channel, y.data()));
    return out;
}

void test_points() {
    const Library lib = grid({1, 2, 3, 4, 5});
    const std::vector<double> y = {10, 20, 30, 40, 50};
    const auto channels = make_channels(lib, points({2.0, 2.5, 0.5, 5.5, 5.0}), 1.0);
    CHECK(channels.size() == 5);
    CHECK(channels[0].kind == Channel::Kind::Point && channels[0].j0 == 1 && channels[0].w0 == 1.0 && channels[0].w1 == 0.0);
    CHECK(channels[1].kind == Channel::Kind::Point && channels[1].j0 == 1 && channels[1].j1 == 2);
    CHECK_CLOSE(channels[1].w0, 0.5, 1e-15);
    CHECK_CLOSE(channels[1].w1, 0.5, 1e-15);
    CHECK(channels[2].kind == Channel::Kind::Zero);  // left of the grid
    CHECK(channels[3].kind == Channel::Kind::Zero);  // right of the grid
    CHECK(channels[4].kind == Channel::Kind::Point && channels[4].j0 == 4 && channels[4].w0 == 1.0);
    const std::vector<double> got = values(channels, y);
    const std::vector<double> expected = {20, 25, 0, 0, 50};
    for (size_t k = 0; k < got.size(); ++k) CHECK_CLOSE(got[k], expected[k], 1e-12);
}

void test_unsorted_grid() {
    // The LVG libraries use line codes as the grid, which are not sorted.
    Library lib = grid({10, 30, 20});
    lib.order = {0, 2, 1};
    lib.xmin = 10;
    lib.xmax = 30;
    const auto channels = make_channels(lib, points({20.0, 25.0, 35.0}), 1.0);
    CHECK(channels[0].kind == Channel::Kind::Point && channels[0].j0 == 2 && channels[0].w0 == 1.0);
    CHECK(channels[1].kind == Channel::Kind::Point && channels[1].j0 == 2 && channels[1].j1 == 1);
    CHECK_CLOSE(values(channels, {1, 3, 2})[1], 2.5, 1e-12);  // halfway between the values at 20 and 30
    CHECK(channels[2].kind == Channel::Kind::Zero);
}

void test_redshift_moves_the_observation_onto_the_grid() {
    const Library lib = grid({1, 2, 3, 4, 5});
    const std::vector<double> y = {10, 20, 30, 40, 50};
    const double xnorm = 1.0 / 1.02;
    // 4.08 is 4.00 on the grid: v05's exact test compares with 4.08 itself, so
    // this is an "interpolation" that ends on the grid point.
    const auto channels = make_channels(lib, points({4.08, 2.55, 5.20, 1.02}), xnorm);
    const std::vector<double> got = values(channels, y);
    CHECK_CLOSE(got[0], 40, 1e-12);
    CHECK_CLOSE(got[1], 25, 1e-12);
    CHECK(channels[2].kind == Channel::Kind::Zero);  // 5.20 / 1.02 is beyond the grid
    CHECK_CLOSE(got[3], 10, 1e-12);                  // at the first grid point
}

void test_filter_curve() {
    const Library lib = grid({1, 2, 3, 4, 5});
    FilterCurve line;  // a linear response from 1.5 to 4.5
    for (int i = 0; i <= 6; ++i) {
        line.x.push_back(1.5 + 0.5 * i);
        line.y.push_back(line.x.back());
    }
    FilterCurve elsewhere;  // no overlap with the grid
    elsewhere.x = {10, 20};
    elsewhere.y = {1, 1};
    FilterCurve dark;  // overlaps, but has no response on the grid points
    dark.x = {1.2, 4.8};
    dark.y = {0, 0};
    const FilterCurve* filters[] = {&line, &elsewhere, &dark, nullptr};
    const auto channels = make_channels(lib, points({3.0, 3.0, 3.0, 3.0}), 1.0, {filters, filters + 4});

    CHECK(channels[0].kind == Channel::Kind::Filter && channels[0].filtered);
    CHECK(channels[0].weight == std::vector<double>({0.0, 2.0, 3.0, 4.0, 0.0}));
    std::vector<double> square, identity;
    for (int i = 1; i <= 5; ++i) {
        square.push_back(double(i * i));
        identity.push_back(double(i));
    }
    // response-weighted mean over the grid points 2, 3, 4 with weights 2, 3, 4
    CHECK_CLOSE(values(channels, square)[0], 11.0, 1e-12);
    CHECK_CLOSE(values(channels, identity)[0], 29.0 / 9.0, 1e-12);

    CHECK(channels[1].kind == Channel::Kind::Point && !channels[1].filtered);  // falls back to the point rule
    CHECK_CLOSE(values(channels, square)[1], 9.0, 1e-12);
    CHECK(channels[2].kind == Channel::Kind::Zero);
    CHECK_CLOSE(values(channels, square)[2], 0.0, 1e-12);
    CHECK(channels[3].kind == Channel::Kind::Point && !channels[3].filtered);
}

void test_filter_curve_is_scaled_like_the_observation() {
    const Library lib = grid({1, 2, 3, 4, 5});
    FilterCurve line;
    for (int i = 0; i <= 6; ++i) {
        line.x.push_back(1.53 + 0.51 * i);  // 1.5 to 4.5 on the grid, observed at z = 0.02
        line.y.push_back(line.x.back());
    }
    const FilterCurve* filters[] = {&line};
    const auto channels = make_channels(lib, points({3.06}), 1.0 / 1.02, {filters, filters + 1});
    // on the grid the response runs from 1.5 to 4.5 and equals 1.02 x there
    CHECK(channels[0].kind == Channel::Kind::Filter);
    CHECK_CLOSE(channels[0].weight[1], 2.0 * 1.02, 1e-12);
    CHECK_CLOSE(channels[0].weight[4], 0.0, 1e-12);
    const std::vector<double> square = {1, 4, 9, 16, 25};
    CHECK_CLOSE(values(channels, square)[0], 11.0, 1e-12);  // the factor 1.02 cancels
}

void test_spline() {
    // A straight line is reproduced exactly; 0 outside the range.
    const std::vector<double> x = {0, 1, 2, 3, 4}, line = {1, 3, 5, 7, 9};
    const std::vector<double> at = {-1.0, 0.0, 0.5, 1.5, 2.5, 3.0, 4.0, 5.0};
    const std::vector<double> expected_line = {0, 1, 2, 4, 6, 7, 9, 0};
    const std::vector<double> got_line = natural_spline(x, line, at);
    for (size_t k = 0; k < at.size(); ++k) CHECK_CLOSE(got_line[k], expected_line[k], 1e-12);
    // Three points (0,0), (1,1), (2,0): by hand, 1.5 x - 0.5 x^3 on [0,1].
    const std::vector<double> got = natural_spline({0, 1, 2}, {0, 1, 0}, {0.0, 0.5, 1.0, 1.5, 2.0});
    const std::vector<double> expected = {0.0, 0.6875, 1.0, 0.6875, 0.0};
    for (size_t k = 0; k < got.size(); ++k) CHECK_CLOSE(got[k], expected[k], 1e-12);
}

void test_reading_a_curve() {
    // Rows of one wavelength -- a curve printed to few decimals has them -- are
    // one row, the mean of their transmissions.
    std::istringstream printed(
        "# wavelength_um transmission\n"
        "1.0  0.0\n"
        "2.0  0.2\n"
        "2.0  0.4\n"
        "2.0  0.9\n"
        "3.0  1.0\n");
    const FilterCurve curve = read_filter_curve(printed, "printed.dat");
    CHECK((curve.x == std::vector<double>({1.0, 2.0, 3.0})));
    CHECK_CLOSE(curve.y[0], 0.0, 0.0);
    CHECK_CLOSE(curve.y[1], 0.5, 1e-15);
    CHECK_CLOSE(curve.y[2], 1.0, 0.0);
    // the wavelengths must not decrease, and there must be two of them
    std::istringstream down("1.0 0.0\n3.0 1.0\n2.0 0.5\n"), one("2.0 0.0\n2.0 1.0\n"), none("# nothing\n1.0\n");
    CHECK_THROWS(read_filter_curve(down, "down.dat"));
    CHECK_THROWS(read_filter_curve(one, "one.dat"));
    CHECK_THROWS(read_filter_curve(none, "none.dat"));
}

}  // namespace

void test_filter_list() {
    // the list file of v05: one row per point of the observation, its second
    // column the file of the curve; relative to the list, as v05 takes it
    const std::string text =
        "#      wavelength_um   filter_curve\n"
        "#\n"
        "                 3.6    \"filters/a.dat\"\n"
        "                 4.5    filters/b.dat\n"
        "                 5.8    none\n"
        "                 8.0    /elsewhere/c.dat\n"
        "                24      NULL\n";
    std::istringstream stream(text);
    const std::vector<std::string> files = read_filter_list(stream, "/runs/arp220/filter.list", 5);
    CHECK((files == std::vector<std::string>({"/runs/arp220/filters/a.dat", "/runs/arp220/filters/b.dat", "",
                                              "/elsewhere/c.dat", ""})));
    std::istringstream plain("3.6  filters/a.dat\n");
    CHECK(read_filter_list(plain, "filter.list", 1) == std::vector<std::string>({"filters/a.dat"}));
    // v05 fits on without the filters when the list has not one row per
    // point; here it is an error, as is a row without a curve file
    std::istringstream four(text), broken("3.6\n");
    CHECK_THROWS(read_filter_list(four, "filter.list", 4));
    CHECK_THROWS(read_filter_list(broken, "filter.list", 1));
}

static void run_tests() {
    test_points();
    test_unsorted_grid();
    test_redshift_moves_the_observation_onto_the_grid();
    test_filter_curve();
    test_filter_curve_is_scaled_like_the_observation();
    test_reading_a_curve();
    test_spline();
    test_filter_list();
}

TEST_MAIN()
