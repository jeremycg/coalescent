#include "../src/dsp/completed_path.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>

static void require(bool condition, const char* message) {
    if (!condition) {
        std::fprintf(stderr, "completed_path: %s\n", message);
        std::exit(1);
    }
}

static void testDemandCapture(int period) {
    coalescent::CompletedPath<256> continuous, scheduled;
    continuous.setMarkerAges(0.f, 3000.f);
    scheduled.setMarkerAges(0.f, 3000.f);
    continuous.push(0.f, 1.f, -1.f, 1.f);
    scheduled.push(0.f, 1.f, -1.f, 1.f);
    const int interval = 500;
    int clock = interval;
    int commits = 0, captured = 0;
    for (int i = 0; i <= 20 * period; ++i) {
        const int phase = i % period;
        const float angle = 6.283185307f * phase / period;
        const float x = phase == period / 2 ? 10.f : std::sin(angle);
        const float y = std::cos(angle);
        const float marker = phase == period - 1 ? -1.f : 1.f;
        continuous.push(x, y, marker, 1.f);
        clock = std::min(interval, clock + 1);
        if (scheduled.push(x, y, marker, 1.f, clock >= interval, false,
                           static_cast<float>(interval))) {
            ++commits;
            clock = 0;
            require(scheduled.pathSize() == continuous.pathSize(),
                    "selected cycle changed resolution");
            for (int j = 0; j < scheduled.pathSize(); ++j) {
                require(scheduled.path()[j].x == continuous.path()[j].x &&
                        scheduled.path()[j].y == continuous.path()[j].y,
                        "selected cycle differs from full-rate capture");
            }
            float peak = 0.f;
            for (int j = 0; j < scheduled.pathSize(); ++j)
                peak = std::max(peak, scheduled.path()[j].x);
            require(peak == 10.f, "scheduled capture lost a one-sample tail");
        }
        captured += scheduled.isCapturing() ? 1 : 0;
    }
    if (period < interval) {
        require(commits >= 3 && commits <= 4, "fast-cycle publication cadence");
        require(captured < 20 * period / 3, "throttled capture still builds most cycles");
    } else {
        require(commits == 20, "long cycles lost alternate publications");
        require(captured >= 20 * period, "long-cycle capture was interrupted");
    }
    // Discontinuity while throttled keeps the old guide but aborts any work.
    const float oldX = scheduled.path()[0].x;
    scheduled.push(100.f, 100.f, -1.f, 1.f, false, true, interval);
    require(!scheduled.isCapturing() && scheduled.hasPath() &&
            scheduled.path()[0].x == oldX, "reset while throttled lost its grace period");
    scheduled.push(100.f, 100.f, 1.f, 1.f, false, false, interval);
    require(!scheduled.isCapturing(), "throttled reset started partial capture");
    scheduled.push(100.f, 100.f, 1.f, 4000.f, false, false, interval);
    require(!scheduled.hasPath(), "idle capture failed to expire a stale path");
    // Readiness mid-cycle cannot start a partial path.
    scheduled.push(0.f, 0.f, 1.f, 1.f, true, false, interval);
    require(!scheduled.isCapturing(), "readiness started a mid-cycle path");
    scheduled.push(0.f, 0.f, -1.f, 1.f, true, false, interval);
    scheduled.push(0.f, 0.f, 1.f, 1.f, true, false, interval);
    require(scheduled.isCapturing() && !scheduled.hasPath(),
            "capture failed to re-arm at a real marker after expiry");
}

int main() {
    testDemandCapture(100);
    testDemandCapture(1000);
    constexpr float PI = 3.14159265358979323846f;

    // A densely and irregularly sampled closed orbit should become a stable,
    // bounded loop without publishing the startup fragment.
    coalescent::CompletedPath<64> circle;
    circle.setMarkerAges(0.01f, 100.f);
    for (int i = -7; i <= 3 * 257 + 9; ++i) {
        const float phase = 2.f * PI * i / 257.f;
        const float warp = phase + 0.015f * std::sin(3.f * phase);
        circle.push(std::cos(warp), std::sin(warp), std::sin(phase), 0.025f);
    }
    require(circle.hasPath(), "a complete second crossing did not publish");
    require(circle.isClosed(), "a closed orbit was classified as open");
    const auto* loop = circle.path();
    const int circleCount = circle.pathSize();
    float minRadius = 10.f, maxRadius = 0.f;
    float maxSegment = 0.f;
    for (int i = 0; i < circleCount; ++i) {
        const float radius = std::sqrt(loop[i].x * loop[i].x + loop[i].y * loop[i].y);
        minRadius = std::min(minRadius, radius);
        maxRadius = std::max(maxRadius, radius);
        const int j = (i + 1) % circleCount;
        const float dx = loop[j].x - loop[i].x;
        const float dy = loop[j].y - loop[i].y;
        const float segment = std::sqrt(dx * dx + dy * dy);
        maxSegment = std::max(maxSegment, segment);
    }
    require(minRadius > 0.998f && maxRadius < 1.002f, "circle sampling left the source polyline");
    require(maxSegment < 0.25f, "closed-loop simplification is too coarse");

    // A one-sample excursion must survive repeated bounded-buffer simplification.
    coalescent::CompletedPath<32> tail;
    tail.setMarkerAges(0.f, 2000.f);
    tail.push(0.f, 0.f, -1.f, 1.f);
    tail.push(0.f, 0.f, 1.f, 1.f);
    for (int i = 1; i <= 1000; ++i) {
        const float x = i == 500 ? 10.f : 0.f;
        tail.push(x, i * 0.01f, i == 1000 ? -1.f : 1.f, 1.f);
    }
    tail.push(0.f, 10.01f, 1.f, 1.f);
    require(tail.hasPath(), "simplified path did not publish");
    float maxTail = -100.f;
    for (int i = 0; i < tail.pathSize(); ++i)
        maxTail = std::max(maxTail, tail.path()[i].x);
    require(maxTail > 9.f, "simplification removed a narrow excursion");

    // Even an adversarial reversal on every sample must stay bounded and leave
    // room for the closing marker (protected turns cannot fill the buffer forever).
    coalescent::CompletedPath<16> zigzag;
    zigzag.setMarkerAges(0.f, 1000.f);
    zigzag.push(0.f, 0.f, -1.f, 1.f);
    zigzag.push(0.f, 0.f, 1.f, 1.f);
    for (int i = 1; i <= 500; ++i)
        zigzag.push(i & 1 ? 1.f : -1.f, i * 0.01f, i == 500 ? -1.f : 1.f, 1.f);
    zigzag.push(0.f, 5.01f, 1.f, 1.f);
    require(zigzag.hasPath() && zigzag.pathSize() <= 16,
            "reversal-heavy path exhausted its bounded buffer");

    // Open paths remain open so the UI can ping-pong instead of drawing a false chord.
    coalescent::CompletedPath<16> open;
    open.setMarkerAges(0.f, 100.f);
    open.push(0.f, 0.f, -1.f, 1.f);
    open.push(0.f, 0.f, 1.f, 1.f);
    for (int i = 1; i <= 10; ++i)
        open.push((float) i, 0.f, i == 10 ? -1.f : 1.f, 1.f);
    open.push(11.f, 0.f, 1.f, 1.f);
    require(open.hasPath() && !open.isClosed(), "an open path was forced closed");

    // A discontinuity keeps the last guide during its grace period but must not
    // connect pre-reset and post-reset states.
    const float oldStart = open.path()[0].x;
    open.push(100.f, 0.f, -1.f, 1.f, true, true);
    require(open.hasPath() && open.path()[0].x == oldStart,
            "discontinuity immediately discarded the completed path");
    open.push(100.f, 0.f, 1.f, 1.f);
    for (int i = 1; i <= 10; ++i)
        open.push(100.f + i, 0.f, i == 10 ? -1.f : 1.f, 1.f);
    open.push(111.f, 0.f, 1.f, 1.f);
    require(open.path()[0].x >= 99.f, "discontinuity introduced a chord from the old state");

    // Suppressed commits discard completed work without invalidating an older path.
    const float heldStart = open.path()[0].x;
    open.push(112.f, 0.f, -1.f, 1.f);
    open.push(113.f, 0.f, 1.f, 1.f, false);
    require(open.path()[0].x == heldStart, "commit throttling changed the published path");

    // With no accepted marker for the configured model-time limit, the guide
    // must expire rather than orbit forever after the live system has reached rest.
    open.push(113.f, 0.f, 1.f, 1000.f);
    require(!open.hasPath() && open.pathSize() == 0, "stale completed path did not expire");

    using Point = coalescent::CompletedPath<16>::Point;
    const Point line[2] = {Point(0.f, 0.f), Point(10.f, 0.f)};
    auto identity = [](float value) { return value; };
    Point head = coalescent::sampleCompletedPath(line, 2, false, 0.25f, identity, identity);
    require(std::fabs(head.x - 5.f) < 1e-5f, "open-path outward sampling is wrong");
    head = coalescent::sampleCompletedPath(line, 2, false, 0.75f, identity, identity);
    require(std::fabs(head.x - 5.f) < 1e-5f, "open-path return sampling is wrong");

    coalescent::CompletedPathMetric<16> metric;
    Point polygon[5] = {Point(0.f, 0.f), Point(0.f, 0.f), Point(3.f, 1.f),
                        Point(4.f, -2.f), Point(0.f, 0.f)};
    for (int size = 0; size <= 5; ++size) {
        for (bool closed : {false, true}) {
            for (float scale : {0.f, 0.5f, 3.f}) {
                auto mapX = [scale](float x) { return x * scale + 12.f; };
                auto mapY = [](float y) { return 20.f - y * 2.f; };
                metric.rebuild(polygon, size, closed, mapX, mapY);
                for (int i = -100; i <= 200; ++i) {
                    const float lap = i / 100.f;
                    const Point expected = coalescent::sampleCompletedPath(
                        polygon, size, closed, lap, mapX, mapY);
                    const Point actual = metric.sample(polygon, lap);
                    require(std::fabs(expected.x - actual.x) < 1e-5f &&
                            std::fabs(expected.y - actual.y) < 1e-5f,
                            "cached metric differs after path/mapping change");
                }
            }
        }
    }
    metric.rebuild(line, 2, false, identity, identity);
    require(std::fabs(metric.sample(line, 0.5f).x - 10.f) < 1e-5f,
            "cached open path misses the tail endpoint");
    std::puts("completed_path: capture + cached metric ok");
    return 0;
}
