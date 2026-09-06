#include "../src/dsp/display_snapshot.hpp"

#include <array>
#include <atomic>
#include <cstdio>
#include <cstdlib>
#include <thread>

namespace {
struct Frame {
    std::uint64_t sequence = 0;
    std::array<std::uint64_t, 256> payload{};
};

void require(bool condition) {
    if (!condition) {
        std::fprintf(stderr, "snapshot: torn, stale, or reclaimed reader frame\n");
        std::abort();
    }
}

void stress(bool slowProducer) {
    coalescent::DisplaySnapshot<Frame> snapshot;
    std::atomic<bool> start{false}, done{false};
    const std::uint64_t publications = 40000;
    std::thread producer([&]() {
        while (!start.load(std::memory_order_acquire))
            std::this_thread::yield();
        for (std::uint64_t sequence = 1; sequence <= publications; ++sequence) {
            Frame& frame = snapshot.writable();
            frame.sequence = sequence;
            frame.payload.fill(sequence);
            snapshot.publish();
            if (slowProducer)
                std::this_thread::yield();
        }
        done.store(true, std::memory_order_release);
    });
    start.store(true, std::memory_order_release);
    std::uint64_t previous = 0;
    do {
        const Frame& frame = snapshot.consume();
        const auto sequence = frame.sequence;
        require(sequence >= previous);
        for (std::size_t i = 0; i < frame.payload.size(); ++i) {
            require(frame.payload[i] == sequence);
            if (!slowProducer && i % 64 == 0)
                std::this_thread::yield();
        }
        require(frame.sequence == sequence);
        previous = sequence;
    } while (!done.load(std::memory_order_acquire));
    producer.join();
    const Frame& final = snapshot.consume();
    require(final.sequence == publications);
    for (auto value : final.payload)
        require(value == publications);
    require(&snapshot.consume() == &final);
}
} // namespace

int main() {
    stress(false);
    stress(true);
    std::puts("snapshot: concurrent fast/slow producer and held-reader frames PASS");
}
