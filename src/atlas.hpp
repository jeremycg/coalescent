#pragma once

// Signal Atlas is presentation-only. Read Rack's theme preference on the UI
// thread; engine state and display snapshots do not depend on the theme.
namespace atlas {

inline NVGcolor text() {
    return rack::settings::preferDarkPanels ? nvgRGB(232, 234, 233) : nvgRGB(30, 34, 35);
}

inline NVGcolor muted() {
    return rack::settings::preferDarkPanels ? nvgRGB(149, 157, 159) : nvgRGB(100, 109, 112);
}

inline std::shared_ptr<rack::window::Font> labelFont() {
    return APP->window->loadFont(rack::asset::system("res/fonts/Nunito-Bold.ttf"));
}

inline void labelText(NVGcontext* vg, float x, float y, const char* text) {
    // Use DejaVu for captions containing Greek letters or event arrows. Do not
    // reset/register fallbacks on Rack's shared Nunito font: resetting it also
    // discards its glyph cache and affects other modules using that font.
    for (const unsigned char* p = reinterpret_cast<const unsigned char*>(text); *p; ++p) {
        if (*p >= 0x80) {
            auto font = APP->window->loadFont(rack::asset::system("res/fonts/DejaVuSans.ttf"));
            nvgSave(vg);
            if (font)
                nvgFontFaceId(vg, font->handle);
            nvgText(vg, x, y, text, nullptr);
            nvgRestore(vg);
            return;
        }
    }
    nvgText(vg, x, y, text, nullptr);
}

// Existing plot palettes specify luminous inks. Preserve their hue and alpha,
// but use darker inks on paper instead of changing the underlying trace data.
inline NVGcolor ink(NVGcolor color) {
    if (rack::settings::preferDarkPanels)
        return color;
    const float high = std::max(color.r, std::max(color.g, color.b));
    const float low = std::min(color.r, std::min(color.g, color.b));
    if (high <= 0.f)
        return color;
    const float lightness = (high + low) * 0.5f;
    const float target = high < 0.35f ? 0.48f : 0.28f;
    const float chroma = high - low;
    const float denominator = 1.f - std::fabs(2.f * lightness - 1.f);
    const float saturation = denominator > 0.f ? chroma / denominator : 0.f;
    const float newChroma = 2.f * target * saturation;
    const float scale = chroma > 0.f ? newChroma / chroma : 0.f;
    const float offset = target - newChroma * 0.5f;
    color.r = (color.r - low) * scale + offset;
    color.g = (color.g - low) * scale + offset;
    color.b = (color.b - low) * scale + offset;
    return color;
}

inline NVGcolor rgb(unsigned char r, unsigned char g, unsigned char b) {
    return ink(nvgRGB(r, g, b));
}
inline NVGcolor rgba(unsigned char r, unsigned char g, unsigned char b, unsigned char a) {
    return ink(nvgRGBA(r, g, b, a));
}
inline NVGcolor hsla(float h, float s, float l, unsigned char a) {
    return ink(nvgHSLA(h, s, l, a));
}

struct Caption : rack::widget::TransparentWidget {
    std::string title;

    void draw(const DrawArgs& args) override {
        auto font = labelFont();
        if (!font)
            return;
        nvgSave(args.vg);
        nvgFontFaceId(args.vg, font->handle);
        nvgTextLetterSpacing(args.vg, 0.f);
        nvgTextAlign(args.vg, NVG_ALIGN_LEFT | NVG_ALIGN_MIDDLE);
        nvgFontSize(args.vg, rack::mm2px(5.f));
        nvgFillColor(args.vg, nvgRGB(18, 26, 28));
        nvgText(args.vg, rack::mm2px(8.f), rack::mm2px(3.8f), title.c_str(), nullptr);
        nvgTextAlign(args.vg, NVG_ALIGN_CENTER | NVG_ALIGN_MIDDLE);
        nvgFontSize(args.vg, rack::mm2px(2.1f));
        nvgFillColor(args.vg, muted());
        nvgText(args.vg, box.size.x * 0.5f, rack::mm2px(125.1f), "COALESCENT", nullptr);
        nvgRestore(args.vg);
    }
};

inline void addCaption(rack::app::ModuleWidget* widget, const char* title) {
    auto* caption = new Caption;
    caption->title = title;
    caption->box.size = widget->box.size;
    widget->addChild(caption);
}

struct Knob : rack::app::SvgKnob {
    explicit Knob(bool small = false) {
        minAngle = -(small ? 0.75f : 0.83f) * M_PI;
        maxAngle = -minAngle;
        setSvg(rack::Svg::load(rack::asset::plugin(pluginInstance,
            small ? "res/atlas/Trim.svg" : "res/atlas/Knob.svg")));
        shadow->opacity = 0.12f;
    }

    void draw(const DrawArgs& args) override {
        const rack::math::Vec center = box.size.mult(0.5f);
        const float outer = center.x + rack::mm2px(0.7f);
        nvgSave(args.vg);
        nvgBeginPath(args.vg);
        for (int tick = 0; tick <= 10; ++tick) {
            const float angle = minAngle + (maxAngle - minAngle) * tick / 10.f;
            const float inner = outer - rack::mm2px(tick % 5 == 0 ? 0.7f : 0.4f);
            nvgMoveTo(args.vg, center.x + inner * std::sin(angle), center.y - inner * std::cos(angle));
            nvgLineTo(args.vg, center.x + outer * std::sin(angle), center.y - outer * std::cos(angle));
        }
        nvgStrokeColor(args.vg, muted());
        nvgStrokeWidth(args.vg, 0.65f);
        nvgStroke(args.vg);
        nvgRestore(args.vg);
        SvgKnob::draw(args);
    }
};

struct SnapKnob : Knob {
    SnapKnob() { snap = true; }
};

struct Trim : Knob {
    Trim() : Knob(true) {}
};

struct Port : rack::app::SvgPort {
    Port() {
        setSvg(rack::Svg::load(rack::asset::plugin(pluginInstance, "res/atlas/Port.svg")));
        shadow->opacity = 0.08f;
    }
};

struct Button : rack::app::SvgSwitch {
    Button() {
        momentary = true;
        addFrame(rack::Svg::load(rack::asset::plugin(pluginInstance, "res/atlas/Button.svg")));
        addFrame(rack::Svg::load(rack::asset::plugin(pluginInstance, "res/atlas/Button-down.svg")));
        shadow->opacity = 0.08f;
    }
};

} // namespace atlas
