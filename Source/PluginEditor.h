#pragma once

#include "PluginProcessor.h"

// Display de balance tonal: curva promediada del master (1/3 de octava)
// comparada contra una curva de referencia segun el genero.
class TonalDisplay : public juce::Component, private juce::Timer
{
public:
    explicit TonalDisplay (NextLevelProcessor& p);
    ~TonalDisplay() override { stopTimer(); }

    void paint (juce::Graphics&) override;
    void captureReference();
    void resetAverage() { firstFrame = true; haveData = false; }

    static constexpr int N = NextLevelProcessor::numBands;
    const std::array<float, N>& curve() const { return curveDb; }
    const std::array<float, N>& bandCenters() const { return centers; }
    bool hasSpectrum() const { return haveData; }

    // Curva fina (1/12 de octava, 25 Hz a ~18 kHz), ya suavizada: es la que se dibuja
    static constexpr int M = 114;
    const std::array<float, M>& fineCurve() const { return fineDb; }
    const std::array<float, M>& fineFreqs() const { return fineF; }

private:
    static constexpr int fftOrder = 14;
    static constexpr int fftSize = 1 << fftOrder;

    void timerCallback() override;
    void analyse();
    std::array<float, N> reference (int genre, bool& valid) const;

    NextLevelProcessor& proc;
    juce::dsp::FFT fft { fftOrder };
    juce::dsp::WindowingFunction<float> window { (size_t) fftSize, juce::dsp::WindowingFunction<float>::hann };
    std::array<float, fftSize> ring {};
    std::vector<float> fftData = std::vector<float> (2 * fftSize, 0.0f);
    int ringPos = 0, newCount = 0;
    std::array<double, N> power {};
    std::array<float, N> curveDb {};   // curva normalizada (promedio 0 dB)
    std::array<float, N> centers {};
    std::array<double, M> finePower {};
    std::array<float, M> fineDb {};
    std::array<float, M> fineF {};
    std::vector<double> cum = std::vector<double> (fftSize / 2 + 1, 0.0);
    bool firstFrame = true, haveData = false;

    JUCE_DECLARE_NON_COPYABLE_WITH_LEAK_DETECTOR (TonalDisplay)
};

// Medidores: LUFS (momentaneo, corto plazo, integrado), pico y niveles L/R en dB.
class LoudnessPanel : public juce::Component, private juce::Timer
{
public:
    explicit LoudnessPanel (NextLevelProcessor& p) : proc (p) { startTimerHz (20); }
    ~LoudnessPanel() override { stopTimer(); }
    void paint (juce::Graphics&) override;

private:
    void timerCallback() override { repaint(); }
    NextLevelProcessor& proc;
};

// EQ grafico estilo Pro-Q: nodos arrastrables sobre la curva de respuesta.
// Arrastrar = frecuencia y ganancia | rueda = Q | doble clic = agregar/quitar banda | clic derecho = tipo.
class ProEqDisplay : public juce::Component, private juce::Timer
{
public:
    ProEqDisplay (NextLevelProcessor& p, TonalDisplay& spectrum);
    ~ProEqDisplay() override { stopTimer(); }

    void paint (juce::Graphics&) override;
    void mouseDown (const juce::MouseEvent&) override;
    void mouseDrag (const juce::MouseEvent&) override;
    void mouseUp (const juce::MouseEvent&) override;
    void mouseDoubleClick (const juce::MouseEvent&) override;
    void mouseWheelMove (const juce::MouseEvent&, const juce::MouseWheelDetails&) override;

private:
    static constexpr int nb = NextLevelProcessor::numPq;

    void timerCallback() override { repaint(); }
    juce::Rectangle<float> plot() const;
    float freqToX (float f) const;
    float xToFreq (float x) const;
    float dbToY (float d) const;
    float yToDb (float y) const;
    float getP (int band, int kind) const;
    void setP (int band, int kind, float v);
    juce::Point<float> nodePos (int band) const;
    int hitTest (juce::Point<float> pos) const;
    void endGestures();

    NextLevelProcessor& proc;
    TonalDisplay& spec;
    int selected = -1, dragging = -1;

    JUCE_DECLARE_NON_COPYABLE_WITH_LEAK_DETECTOR (ProEqDisplay)
};

// Lienzo de tamano fijo (960x810) que se escala para ajustarse a la ventana.
struct Canvas : public juce::Component
{
    std::function<void (juce::Graphics&)> onPaint;
    void paint (juce::Graphics& g) override { if (onPaint) onPaint (g); }
};

// Aspecto de equipo de rack: perillas oscuras con aguja, faders metalicos, LEDs, pantallas hundidas.
class RackLookAndFeel : public juce::LookAndFeel_V4
{
public:
    RackLookAndFeel();
    void drawRotarySlider (juce::Graphics&, int x, int y, int w, int h, float pos, float a0, float a1, juce::Slider&) override;
    void drawLinearSlider (juce::Graphics&, int x, int y, int w, int h, float sliderPos, float minPos, float maxPos,
                           juce::Slider::SliderStyle, juce::Slider&) override;
    void drawToggleButton (juce::Graphics&, juce::ToggleButton&, bool highlighted, bool down) override;
    void drawComboBox (juce::Graphics&, int w, int h, bool down, int bx, int by, int bw, int bh, juce::ComboBox&) override;
    void drawButtonBackground (juce::Graphics&, juce::Button&, const juce::Colour&, bool highlighted, bool down) override;
    int getSliderThumbRadius (juce::Slider&) override { return 10; }
};

// Pantalla de inicio con el logo "N" que se desvanece sola (clic para saltarla)
struct Splash : public juce::Component, private juce::Timer
{
    juce::Image logo;
    Splash() { startTimerHz (30); }
    void paint (juce::Graphics& g) override
    {
        auto b = getLocalBounds().toFloat();
        g.setGradientFill (juce::ColourGradient (juce::Colour (0xff2c2e30), 0.0f, 0.0f, juce::Colour (0xff121314), 0.0f, b.getHeight(), false));
        g.fillAll();
        if (logo.isValid())
        {
            auto area = b.withSizeKeepingCentre (b.getWidth() * 0.62f, b.getHeight() * 0.72f).translated (0.0f, -b.getHeight() * 0.05f);
            g.setImageResamplingQuality (juce::Graphics::highResamplingQuality);
            g.drawImage (logo, area, juce::RectanglePlacement::centred);
            g.setColour (juce::Colour (0xffa9b0b6));
            g.setFont (juce::Font (juce::FontOptions (juce::jmax (12.0f, b.getHeight() * 0.045f), juce::Font::bold)));
            g.drawText ("E S S E N T I A L", juce::Rectangle<float> (0.0f, area.getBottom() + b.getHeight() * 0.01f, b.getWidth(), b.getHeight() * 0.07f),
                        juce::Justification::centred);
        }
    }
    void mouseDown (const juce::MouseEvent&) override { frame = 1000; }
private:
    void timerCallback() override
    {
        ++frame;
        if (frame > 60) setAlpha (juce::jmax (0.0f, 1.0f - (float) (frame - 60) / 18.0f));
        if (frame > 78) { stopTimer(); setVisible (false); }
    }
    int frame = 0;
};

class NextLevelEditor : public juce::AudioProcessorEditor, private juce::Timer
{
public:
    explicit NextLevelEditor (NextLevelProcessor& p);
    ~NextLevelEditor() override { stopTimer(); setLookAndFeel (nullptr); }
    void resized() override;
    void paint (juce::Graphics& g) override;
    void paintCanvas (juce::Graphics& g);

private:
    struct Control
    {
        juce::Slider slider;
        juce::Label label;
        std::unique_ptr<juce::AudioProcessorValueTreeState::SliderAttachment> att;
    };

    void timerCallback() override;
    void addControl (Control& c, const juce::String& id, const juce::String& name,
                     juce::Slider::SliderStyle style, juce::Slider::TextEntryBoxPosition box = juce::Slider::TextBoxBelow);

    RackLookAndFeel laf;
    NextLevelProcessor& proc;
    Canvas canvas;
    Splash splash;
    juce::Image logoMark;
    juce::Label presetLabel;
    juce::ComboBox presetBox, apiPresetBox, dynPresetBox, proPresetBox;
    TonalDisplay tonal;
    ProEqDisplay proEq;
    LoudnessPanel loudness;

    juce::Label genreLabel;
    juce::ComboBox genreBox;
    juce::TextButton captureButton { "Capturar referencia" }, resetButton { "Reiniciar curva" },
                     resetLufsButton { "Reiniciar integrado" };
    juce::ToggleButton eqToggle { "EQ activo" }, autoToggle { "Auto" };
    std::unique_ptr<juce::AudioProcessorValueTreeState::ButtonAttachment> autoAtt;
    std::unique_ptr<juce::AudioProcessorValueTreeState::ComboBoxAttachment> genreAtt;
    std::unique_ptr<juce::AudioProcessorValueTreeState::ButtonAttachment> eqAtt;

    Control inputCtl;                // 1 - antes del EQ API
    std::array<Control, 10> eqBands; // 1 - EQ estilo API 560
    std::array<Control, 6> dyn;      // 2 - compresor, drive, paralelo, color, graves, agudos
    std::array<Control, 4> out;      // 4 - ancho, loudness, techo, objetivo LUFS
    juce::Rectangle<int> areaA, areaB, areaOut;

    JUCE_DECLARE_NON_COPYABLE_WITH_LEAK_DETECTOR (NextLevelEditor)
};
