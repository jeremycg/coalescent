// Compare the same production wrappers with scheduled versus continuous guide
// capture in one executable, avoiding cross-build floating-point differences.
// Only the display capture interval is overridden for the reference run.
#include "../src/dsp/completed_path.hpp"
namespace coalescent {
bool continuousReviewCapture = false;
template <int N>
class ReviewPath : public CompletedPath<N> {
public:
    bool push(float x, float y, float marker, float ageDelta,
              bool allowCommit = true, bool discontinuity = false, float interval = 0.f) {
        return CompletedPath<N>::push(x, y, marker, ageDelta, allowCommit, discontinuity,
            continuousReviewCapture ? 0.f : interval);
    }
};
} // namespace coalescent
#define CompletedPath ReviewPath

#include <rack.hpp>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <memory>

rack::Plugin* pluginInstance = nullptr;
#define TRAIL AXON_TRAIL
#define ORBIT_N AXON_ORBIT_N
#define ORBIT_SECS AXON_ORBIT_SECS
#include "../src/neuron/Axon.cpp"
#undef ORBIT_SECS
#undef ORBIT_N
#undef TRAIL
#define TRAIL SOMA_TRAIL
#define ORBIT_N SOMA_ORBIT_N
#define ORBIT_SECS SOMA_ORBIT_SECS
#include "../src/neuron/Soma.cpp"
#undef ORBIT_SECS
#undef ORBIT_N
#undef TRAIL
#undef CompletedPath

template <typename T>
std::uint64_t benchmark(const char* name, int voices, float pitch, float current) {
    std::unique_ptr<T> module(new T);
    module->inputs[T::VOCT_INPUT].channels = voices;
    module->params[T::PITCH_PARAM].setValue(pitch);
    module->params[T::CURRENT_PARAM].setValue(current);
    for (auto& output : module->outputs)
        output.channels = 1;
    rack::engine::Module::ProcessArgs args;
    args.sampleRate = 48000.f;
    args.sampleTime = 1.f / args.sampleRate;
    args.frame = 0;
    for (int i = 0; i < 48000; ++i, ++args.frame)
        module->process(args);
    const auto start = std::chrono::steady_clock::now();
    for (int i = 0; i < 480000; ++i, ++args.frame)
        module->process(args);
    const double seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - start).count();
    // Hash an additional second outside the timing loop, including every output
    // and channel. Display-only changes must not alter the rendered voltages.
    std::uint64_t hash = UINT64_C(14695981039346656037);
    for (int i = 0; i < 48000; ++i, ++args.frame) {
        module->process(args);
        for (auto& output : module->outputs) {
            for (int channel = 0; channel < output.getChannels(); ++channel) {
                const float value = output.getVoltage(channel);
                std::uint32_t bits;
                std::memcpy(&bits, &value, sizeof(bits));
                hash ^= bits;
                hash *= UINT64_C(1099511628211);
            }
        }
    }
    std::printf("%s voices=%2d pitch=%g current=%g: %.1f ns/sample %.2f%% core outputs=%016llx\n",
        name, voices, pitch, current, seconds * 1e9 / 480000, seconds * 10.,
        static_cast<unsigned long long>(hash));
    return hash;
}

int main() {
    rack::random::init();
    std::uint64_t hashes[2][6];
    for (int mode = 0; mode < 2; ++mode) {
        coalescent::continuousReviewCapture = mode == 0;
        std::puts(mode == 0 ? "Continuous capture (reference):" : "Scheduled capture:");
        hashes[mode][0] = benchmark<Axon>("Axon", 1, 0.f, 0.6f);
        hashes[mode][1] = benchmark<Axon>("Axon", 16, 0.f, 0.6f);
        hashes[mode][2] = benchmark<Axon>("Axon", 16, -4.f, 0.6f);
        hashes[mode][3] = benchmark<Soma>("Soma", 1, 0.f, 2.f);
        hashes[mode][4] = benchmark<Soma>("Soma", 16, 0.f, 2.f);
        hashes[mode][5] = benchmark<Soma>("Soma", 16, -4.f, 3.25f);
    }
    for (int i = 0; i < 6; ++i) {
        if (hashes[0][i] != hashes[1][i]) {
            std::fprintf(stderr, "Capture scheduling changed output stream %d\n", i);
            return 1;
        }
    }
    std::puts("PASS: all six output-stream hashes match exactly");
}
