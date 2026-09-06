#pragma once

#include <cmath>

namespace coalescent {

// Snap settled finite CVs to their targets rather than leaving denormal tails.
inline float smoothOutput(float current, float target, float alpha, float epsilon) {
    const float delta = target - current;
    return std::fabs(delta) <= epsilon ? target : current + delta * alpha;
}

} // namespace coalescent
