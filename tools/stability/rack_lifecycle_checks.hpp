#pragma once

#include "../../src/dsp/finite.hpp"
#include <cstdio>
#include <cstdlib>

namespace coalescent_test {

template <typename T>
void checkLiveSampleRates(const char* name) {
    T module;
    for (auto& output : module.outputs)
        output.channels = 1;
    std::int64_t frame = 0;
    for (float rate : {48000.f, 44100.f, 96000.f, 192000.f, 32000.f, 48000.f}) {
        rack::engine::Module::SampleRateChangeEvent event;
        event.sampleRate = rate;
        event.sampleTime = 1.f / rate;
        module.onSampleRateChange(event);
        rack::engine::Module::ProcessArgs args;
        args.sampleRate = rate;
        args.sampleTime = 1.f / rate;
        for (int i = 0; i < static_cast<int>(rate / 10.f); ++i) {
            args.frame = frame++;
            module.process(args);
            for (auto& output : module.outputs) {
                if (output.getChannels() < 1 || output.getChannels() > 16)
                    std::abort();
                for (int channel = 0; channel < output.getChannels(); ++channel) {
                    if (!coalescent::isFinite(output.getVoltage(channel))) {
                        std::fprintf(stderr, "%s non-finite after live sample-rate change\n", name);
                        std::abort();
                    }
                }
            }
        }
    }
    std::printf("%s live sample-rate transitions: finite outputs/channel counts PASS\n", name);
}

} // namespace coalescent_test
