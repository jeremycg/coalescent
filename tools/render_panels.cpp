// Render the built plugin's real widgets, not copied implementations. This uses
// Rack's private host APIs and is a developer tool, never part of the plugin.
#include <window/Window.hpp>
#include <engine/Engine.hpp>
#include <system.hpp>
#include <app/Scene.hpp>
#include <patch.hpp>
#include <plugin.hpp>
#undef PRIVATE
#include <rack.hpp>
#include <dlfcn.h>
#include <stb_image_write.h>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <vector>
#include <chrono>
#include <thread>

using namespace rack;

static void require(bool condition, const char* message) {
    if (!condition) {
        std::fprintf(stderr, "Panel verification failed: %s\n", message);
        std::exit(1);
    }
}

static void loadPlugin(Plugin& plugin, const std::string& path) {
    plugin.path = path;
    plugin.handle = dlopen((path + "/plugin.so").c_str(), RTLD_NOW | RTLD_LOCAL);
    if (!plugin.handle) {
        std::fprintf(stderr, "%s\n", dlerror());
        std::exit(1);
    }
    auto initialize = reinterpret_cast<void (*)(Plugin*)>(dlsym(plugin.handle, "init"));
    require(initialize != nullptr, "plugin entry point");
    json_error_t error;
    json_t* manifest = json_load_file((path + "/plugin.json").c_str(), 0, &error);
    require(manifest != nullptr, "plugin manifest");
    plugin.fromJson(manifest);
    initialize(&plugin);
    plugin.modulesFromJson(json_object_get(manifest, "modules"));
    json_decref(manifest);
    rack::plugin::plugins.push_back(&plugin);
}

static void drawPanel(app::ModuleWidget* panel, NVGcontext* vg,
                      NVGLUframebuffer* target, float zoom, int width, int height) {
    panel->step();
    nvgluBindFramebuffer(target);
    glViewport(0, 0, width, height);
    glClearColor(0.f, 0.f, 0.f, 0.f);
    glClear(GL_COLOR_BUFFER_BIT | GL_STENCIL_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
    nvgBeginFrame(vg, width, height, 1.f);
    nvgScale(vg, zoom, zoom);
    widget::Widget::DrawArgs draw;
    draw.vg = vg;
    draw.clipBox = math::Rect(math::Vec(), panel->box.size);
    draw.fb = target;
    panel->draw(draw);
    panel->drawLayer(draw, 1);
    nvgEndFrame(vg);
}

static void setCaptureParam(Module* module, const char* name, float value) {
    for (auto* quantity : module->paramQuantities) {
        if (quantity && quantity->name == name) {
            quantity->setValue(value);
            return;
        }
    }
    require(false, "capture parameter name");
}

int main(int argc, char** argv) {
    if (argc != 4 && argc != 6) {
        std::fprintf(stderr, "Usage: render_panels REPO RACK_SYSTEM OUTPUT_DIR [GALLERY.vcv FUNDAMENTAL_DIR]\n");
        return 2;
    }
    asset::systemDir = argv[2];
    asset::userDir = std::string(argv[3]) + "/user";
    system::createDirectories(asset::userDir);
    system::init();
    logger::init();
    settings::windowSize = math::Vec(1000, 900);
    settings::pixelRatio = 1.f;
    window::init();
    Context context;
    contextSet(&context);
    context.event = new widget::EventState;
    context.engine = new engine::Engine;
    context.engine->setSampleRate(48000.f);
    context.history = new history::State;
    context.patch = new patch::Manager;
    context.window = new window::Window;
    context.scene = new app::Scene;
    glfwMakeContextCurrent(context.window->win);

    Plugin plugin;
    Plugin fundamental;
    loadPlugin(plugin, argv[1]);

    constexpr float zoom = 2.f;
    std::vector<app::ModuleWidget*> gallery;
    if (argc == 6) {
        loadPlugin(fundamental, argv[5]);
        context.patch->load(argv[4]);
        require(context.patch->warningLog.empty(), "gallery load warnings");
        for (auto* panel : context.scene->rack->getModules())
            if (panel->model->plugin == &plugin)
                gallery.push_back(panel);
        require(gallery.size() == plugin.models.size(), "gallery module count");
        // Capture-only knob settings: demonstrate Haptik's held waveform and
        // Finches' split during the ten-second capture. The patch
        // archive is read-only and module mathematics remain untouched.
        for (auto* panel : gallery) {
            if (panel->model->slug == "Haptik")
                setCaptureParam(panel->module, "Freeze", 1.f);
            if (panel->model->slug == "Finches") {
                setCaptureParam(panel->module, "Evolution rate", 4.f);
                setCaptureParam(panel->module, "Mutation diffusion", 0.25f);
                setCaptureParam(panel->module, "Competition locality (branching number)", 1.f);
            }
        }
        // Run the real Rack engine, including Fundamental's polyphonic sources.
        // Drawing at 30 Hz lets wall-clock UI smoothers settle with the DSP.
        NVGcontext* vg = context.window->vg;
        NVGLUframebuffer* target = nvgluCreateFramebuffer(vg, 540, 760, 0);
        require(target != nullptr, "gallery framebuffer");
        const auto start = std::chrono::steady_clock::now();
        for (int frame = 0; frame < 300; ++frame) {
            context.engine->stepBlock(1600);
            for (auto* panel : gallery)
                drawPanel(panel, vg, target, zoom,
                    static_cast<int>(std::round(panel->box.size.x * zoom)), 760);
            glfwPollEvents();
            std::this_thread::sleep_until(start + std::chrono::microseconds((frame + 1) * 1000000LL / 30));
        }
        nvgluBindFramebuffer(nullptr);
        nvgluDeleteFramebuffer(target);
        std::printf("Gallery: 480000 engine frames, 300 UI frames, %.2f seconds wall time\n",
            std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count());
    }
    for (auto* model : plugin.models) {
        std::unique_ptr<app::ModuleWidget> ownedPanel;
        app::ModuleWidget* panel = nullptr;
        for (auto* candidate : gallery)
            if (candidate->model == model)
                panel = candidate;
        if (!panel) {
            Module* ownedModule = model->createModule();
            context.engine->addModule(ownedModule);
            ownedPanel.reset(model->createModuleWidget(ownedModule));
            panel = ownedPanel.get();
        }
        Module* module = panel->module;
        require(panel->getParams().size() == module->params.size(), "parameter count");
        require(panel->getInputs().size() == module->inputs.size(), "input count");
        require(panel->getOutputs().size() == module->outputs.size(), "output count");
        for (auto* child : panel->children) {
            if (dynamic_cast<app::ParamWidget*>(child) || dynamic_cast<app::PortWidget*>(child)) {
                require(child->box.pos.x >= 0.f && child->box.pos.y >= 0.f
                    && child->box.getBottomRight().x <= panel->box.size.x
                    && child->box.getBottomRight().y <= panel->box.size.y, "control bounds");
            }
        }
        if (gallery.empty()) {
            // A four-note chord exercises polyphonic previews where V/OCT exists.
            for (size_t i = 0; i < module->inputs.size(); ++i) {
                const auto* info = module->getInputInfo(i);
                if (info && info->name == "1V/oct pitch") {
                    module->inputs[i].channels = 4;
                    for (int channel = 0; channel < 4; ++channel)
                        module->inputs[i].setVoltage(channel * 0.25f - 1.f, channel);
                }
            }
            for (auto& output : module->outputs)
                output.channels = 1;
            Module::ProcessArgs process;
            process.sampleRate = 48000.f;
            process.sampleTime = 1.f / process.sampleRate;
            for (int frame = 0; frame < 480000; ++frame) {
                process.frame = frame;
                module->process(process);
            }
        }
        const int width = static_cast<int>(std::round(panel->box.size.x * zoom));
        const int height = static_cast<int>(std::round(panel->box.size.y * zoom));
        NVGcontext* vg = context.window->vg;
        NVGLUframebuffer* target = nvgluCreateFramebuffer(vg, width, height, 0);
        if (!target)
            return 1;
        json_t* stateBefore = module->toJson();
        std::vector<unsigned char> lightPixels;
        // Reuse the same widget across light -> dark -> light to exercise theme
        // switching and framebuffer invalidation, not only initial appearance.
        for (int theme = 0; theme < 3; ++theme) {
            settings::preferDarkPanels = theme == 1;
            for (int pass = 0; pass < 3; ++pass) {
                drawPanel(panel, vg, target, zoom, width, height);
            }
            std::vector<unsigned char> pixels(width * height * 4);
            std::vector<unsigned char> flipped(pixels.size());
            glReadPixels(0, 0, width, height, GL_RGBA, GL_UNSIGNED_BYTE, pixels.data());
            for (int y = 0; y < height; ++y)
                std::copy_n(pixels.data() + (height - y - 1) * width * 4, width * 4,
                            flipped.data() + y * width * 4);
            const int surface = (60 * width + 3) * 4;
            const int expected = theme == 1 ? 34 : 245;
            require(std::abs(int(flipped[surface]) - expected) <= 2, "panel theme pixels");
            if (theme == 0)
                lightPixels = flipped;
            if (theme == 2) {
                const int controls = static_cast<int>(mm2px(53.f) * zoom) * width * 4;
                require(std::equal(flipped.begin() + controls, flipped.end(),
                                   lightPixels.begin() + controls), "light/dark/light control pixels");
            }
            const std::string path = std::string(argv[3]) + "/" + model->slug
                + (theme == 1 ? "-dark.png" : theme == 2 ? "-light-return.png" : "-light.png");
            if (!stbi_write_png(path.c_str(), width, height, 4, flipped.data(), width * 4))
                return 1;
            std::printf("%s: %dx%d, %zu controls, %zu inputs, %zu outputs\n", path.c_str(),
                width, height, panel->getParams().size(), panel->getInputs().size(), panel->getOutputs().size());
        }
        json_t* stateAfter = module->toJson();
        require(json_equal(stateBefore, stateAfter), "theme switching changed module state");
        json_decref(stateBefore);
        json_decref(stateAfter);
        nvgluBindFramebuffer(nullptr);
        nvgluDeleteFramebuffer(target);
    }
    context.patch->clear();
    rack::plugin::plugins.clear();
    // Keep the library loaded until Rack has destroyed all plugin-owned objects.
    return 0;
}
