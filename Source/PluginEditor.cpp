#include "PluginEditor.h"

namespace
{
    // Curvas de referencia APROXIMADAS (nivel por banda de 1/3 de octava, en dB, relativo).
    // Son puntos de partida hechos a ojo, no mediciones de canciones reales: ajusta con "Capturar referencia".
    const float anchorDb[12][10] = {
        //  31   63  125  250  500   1k   2k   4k   8k  16k
        { -14,  -3,   0,  -3,  -6,  -9, -12, -15, -20, -30 }, // Pop
        {  -8,   0,   0,  -4,  -8, -11, -14, -17, -22, -32 }, // Hip-Hop / Trap
        {  -8,   0,   0,  -3,  -7, -10, -13, -15, -19, -27 }, // EDM
        { -16,  -5,  -1,  -2,  -5,  -8, -10, -13, -18, -27 }, // Rock
        { -10,   0,   0,  -5,  -9, -11, -13, -16, -21, -31 }, // Reggaeton
        { -20,  -8,  -2,  -1,  -4,  -8, -11, -15, -21, -30 }, // Jazz / Acustico
        { -24, -12,  -4,  -1,  -3,  -8, -12, -17, -24, -34 }, // Clasica
        // Estilos por artista (APROXIMADOS, hechos a ojo: calibra con "Capturar referencia")
        { -12,  -1,   0,  -4,  -8, -10, -12, -14, -17, -24 }, // Feid
        {  -6,   1,   0,  -4,  -8, -11, -14, -17, -22, -31 }, // Bad Bunny
        {  -9,   0,   1,  -3,  -6,  -9, -12, -15, -20, -29 }, // Daddy Yankee
        { -10,   0,   0,  -3,  -7, -10, -12, -14, -17, -25 }, // Rauw Alejandro
        { -10,  -1,   0,  -4,  -7, -10, -12, -14, -18, -26 }  // Blessd
    };

    // Interpola entre anclas separadas una octava (31.5 Hz ... 16 kHz)
    float interpAnchors (const float* v, float f)
    {
        const float x = juce::jlimit (0.0f, 9.0f, std::log2 (f / 31.5f));
        const int i = juce::jmin (8, (int) x);
        return v[i] + (v[i + 1] - v[i]) * (x - (float) i);
    }

    constexpr float toleranceDb = 3.0f;
}

//==============================================================================
TonalDisplay::TonalDisplay (NextLevelProcessor& p) : proc (p)
{
    for (int b = 0; b < N; ++b)
        centers[(size_t) b] = 31.25f * std::pow (2.0f, (float) b / 3.0f);
    for (int k = 0; k < M; ++k)
        fineF[(size_t) k] = 25.0f * std::pow (2.0f, (float) k / 12.0f);

    proc.fifo.reset();
    startTimerHz (30);
}

void TonalDisplay::timerCallback()
{
    float tmp[2048];
    int got;
    while ((got = proc.pullSamples (tmp, 2048)) > 0)
    {
        for (int i = 0; i < got; ++i)
        {
            ring[(size_t) ringPos] = tmp[i];
            ringPos = (ringPos + 1) & (fftSize - 1);
            if (++newCount >= fftSize / 2)
            {
                newCount = 0;
                analyse();
            }
        }
    }
    repaint();
}

void TonalDisplay::analyse()
{
    for (int i = 0; i < fftSize; ++i)
        fftData[(size_t) i] = ring[(size_t) ((ringPos + i) & (fftSize - 1))];
    std::fill (fftData.begin() + fftSize, fftData.end(), 0.0f);

    window.multiplyWithWindowingTable (fftData.data(), (size_t) fftSize);
    fft.performFrequencyOnlyForwardTransform (fftData.data());

    double sr = proc.getSampleRate();
    if (sr <= 0.0) sr = 44100.0;
    const double binHz = sr / (double) fftSize;
    const int nbins = fftSize / 2;

    // Potencia acumulada por bin (para sumar rangos de frecuencia rapido)
    cum[0] = 0.0;
    for (int i = 0; i < nbins; ++i)
        cum[(size_t) i + 1] = cum[(size_t) i] + (double) fftData[(size_t) i] * (double) fftData[(size_t) i];

    // Banda deslizante de 2/3 de octava, un punto cada 1/12 de octava
    std::array<double, M> now {};
    double total = 0.0;
    for (size_t k = 0; k < (size_t) M; ++k)
    {
        const double f  = (double) fineF[k];
        const double lo = f / 1.25992, hi = f * 1.25992;
        const int i0 = juce::jmax (1, (int) std::ceil (lo / binHz));
        const int i1 = juce::jmin (nbins - 1, (int) std::floor (hi / binHz));
        double s;
        if (i1 - i0 + 1 >= 3)
            s = cum[(size_t) i1 + 1] - cum[(size_t) i0];
        else // pocas muestras en graves: promedio de bins vecinos por el ancho de la banda
        {
            const int ic = juce::jlimit (2, nbins - 3, (int) std::lround (f / binHz));
            s = (cum[(size_t) ic + 2] - cum[(size_t) ic - 1]) / 3.0 * ((hi - lo) / binHz);
        }
        now[k] = s;
        total += s;
    }

    if (total < 1.0e-9) return; // silencio: mantiene la ultima curva

    // Promedio lento en el tiempo (~3 s)
    const double hop = (double) (fftSize / 2) / sr;
    const double alpha = std::exp (-hop / 3.0);
    for (size_t k = 0; k < (size_t) M; ++k)
        finePower[k] = firstFrame ? now[k] : alpha * finePower[k] + (1.0 - alpha) * now[k];

    firstFrame = false;
    haveData = true;

    // A dB y suavizado en frecuencia (kernel triangular de 9 puntos) para que la curva se vea como "olas"
    std::array<double, M> raw {}, sm {};
    for (size_t k = 0; k < (size_t) M; ++k)
        raw[k] = 10.0 * std::log10 (juce::jmax (finePower[k], 1.0e-20));
    static const double w[9] = { 1.0, 2.0, 3.0, 4.0, 5.0, 4.0, 3.0, 2.0, 1.0 };
    for (int k = 0; k < M; ++k)
    {
        double acc = 0.0, ws = 0.0;
        for (int j = -4; j <= 4; ++j)
        {
            acc += w[j + 4] * raw[(size_t) juce::jlimit (0, M - 1, k + j)];
            ws  += w[j + 4];
        }
        sm[(size_t) k] = acc / ws;
    }

    // Valores por banda (para comparar con las referencias): se leen de la curva suavizada
    std::array<double, N> bandDb {};
    double mean = 0.0;
    for (size_t b = 0; b < (size_t) N; ++b)
    {
        const double pos = juce::jlimit (0.0, (double) (M - 1), 12.0 * std::log2 ((double) centers[b] / 25.0));
        const int i = juce::jmin (M - 2, (int) pos);
        const double fr = pos - (double) i;
        bandDb[b] = sm[(size_t) i] * (1.0 - fr) + sm[(size_t) i + 1] * fr;
        mean += bandDb[b];
    }
    mean /= (double) N;
    for (size_t b = 0; b < (size_t) N; ++b)
        curveDb[b] = (float) (bandDb[b] - mean);
    for (size_t k = 0; k < (size_t) M; ++k)
        fineDb[k] = (float) (sm[k] - mean);
}

std::array<float, TonalDisplay::N> TonalDisplay::reference (int genre, bool& valid) const
{
    std::array<float, N> r {};
    valid = false;

    if (genre >= 1 && genre <= 12)
    {
        float mean = 0.0f;
        for (size_t b = 0; b < (size_t) N; ++b)
        {
            r[b] = interpAnchors (anchorDb[genre - 1], centers[b]);
            mean += r[b];
        }
        mean /= (float) N;
        for (auto& v : r) v -= mean;
        valid = true;
    }
    else if (genre == NextLevelProcessor::genres.size() - 1 && proc.hasCapture.load())
    {
        for (size_t b = 0; b < (size_t) N; ++b) r[b] = proc.captured[b].load();
        valid = true;
    }
    return r;
}

void TonalDisplay::captureReference()
{
    if (! haveData) return;
    proc.setCapturedCurve (curveDb);
    if (auto* prm = proc.apvts.getParameter ("genre"))
        prm->setValueNotifyingHost (prm->convertTo0to1 ((float) (NextLevelProcessor::genres.size() - 1)));
}

void TonalDisplay::paint (juce::Graphics& g)
{
    g.fillAll (juce::Colour (0xff12151a));

    auto plot = getLocalBounds().toFloat().withTrimmedLeft (36.0f).withTrimmedBottom (20.0f)
                                           .withTrimmedTop (22.0f).withTrimmedRight (12.0f);
    const float fMin = 25.0f, fMax = 18000.0f, dbMin = -24.0f, dbMax = 12.0f;

    auto xOf = [&] (float f) { return plot.getX() + plot.getWidth() * std::log2 (f / fMin) / std::log2 (fMax / fMin); };
    auto yOf = [&] (float db)
    {
        db = juce::jlimit (dbMin, dbMax, db);
        return plot.getBottom() - plot.getHeight() * (db - dbMin) / (dbMax - dbMin);
    };
    // Inclinacion de +3 dB/oct solo para dibujar (el audio normal queda casi plano)
    auto tilt = [] (float f) { return 3.0f * std::log2 (f / 1000.0f); };

    // Rejilla
    g.setFont (11.0f);
    for (float db = dbMin; db <= dbMax + 0.01f; db += 6.0f)
    {
        g.setColour (juce::Colours::white.withAlpha (0.07f));
        g.drawHorizontalLine ((int) yOf (db), plot.getX(), plot.getRight());
        g.setColour (juce::Colours::grey);
        g.drawText (juce::String ((int) db), 0, (int) yOf (db) - 7, 32, 14, juce::Justification::centredRight);
    }
    const struct { float f; const char* t; } marks[] = { { 50, "50" }, { 100, "100" }, { 200, "200" }, { 500, "500" },
                                                          { 1000, "1k" }, { 2000, "2k" }, { 5000, "5k" }, { 10000, "10k" } };
    for (auto& m : marks)
    {
        g.setColour (juce::Colours::white.withAlpha (0.07f));
        g.drawVerticalLine ((int) xOf (m.f), plot.getY(), plot.getBottom());
        g.setColour (juce::Colours::grey);
        g.drawText (m.t, (int) xOf (m.f) - 20, (int) plot.getBottom() + 4, 40, 14, juce::Justification::centred);
    }

    // Referencia (interpolada a la rejilla fina para que se vea suave)
    const int genre = (int) proc.apvts.getRawParameterValue ("genre")->load();
    bool valid = false;
    const auto ref = reference (genre, valid);

    std::array<float, M> refFine {};
    if (valid)
        for (size_t k = 0; k < (size_t) M; ++k)
        {
            const float pos = juce::jlimit (0.0f, (float) (N - 1), 3.0f * std::log2 (fineF[k] / 31.25f));
            const size_t i = (size_t) juce::jmin (N - 2, (int) pos);
            refFine[k] = ref[i] + (ref[i + 1] - ref[i]) * (pos - (float) i);
        }

    if (valid)
    {
        juce::Path band, line;
        for (size_t k = 0; k < (size_t) M; ++k)
        {
            const float x = xOf (fineF[k]);
            const float t = refFine[k] + tilt (fineF[k]);
            k == 0 ? band.startNewSubPath (x, yOf (t + toleranceDb)) : band.lineTo (x, yOf (t + toleranceDb));
            k == 0 ? line.startNewSubPath (x, yOf (t))               : line.lineTo (x, yOf (t));
        }
        for (int k = M - 1; k >= 0; --k)
            band.lineTo (xOf (fineF[(size_t) k]), yOf (refFine[(size_t) k] + tilt (fineF[(size_t) k]) - toleranceDb));
        band.closeSubPath();

        g.setColour (juce::Colour (0xff4aa3ff).withAlpha (0.18f));
        g.fillPath (band);
        g.setColour (juce::Colour (0xff4aa3ff).withAlpha (0.8f));
        g.strokePath (line, juce::PathStrokeType (1.2f, juce::PathStrokeType::curved, juce::PathStrokeType::rounded));
    }

    // Curva medida: suave, verde dentro del rango y naranja fuera
    if (haveData)
    {
        auto pt = [&] (size_t k) { return juce::Point<float> (xOf (fineF[k]), yOf (fineDb[k] + tilt (fineF[k]))); };

        juce::Path area;
        area.startNewSubPath (xOf (fineF[0]), plot.getBottom());
        for (size_t k = 0; k < (size_t) M; ++k) area.lineTo (pt (k));
        area.lineTo (xOf (fineF[(size_t) M - 1]), plot.getBottom());
        area.closeSubPath();
        g.setColour (juce::Colours::white.withAlpha (0.05f));
        g.fillPath (area);

        juce::Path run;
        juce::Colour runCol;
        bool open = false;
        auto flush = [&]
        {
            if (! open) return;
            g.setColour (runCol);
            g.strokePath (run, juce::PathStrokeType (2.5f, juce::PathStrokeType::curved, juce::PathStrokeType::rounded));
            open = false;
        };
        for (size_t k = 0; k + 1 < (size_t) M; ++k)
        {
            const bool inside = ! valid || std::abs (fineDb[k + 1] - refFine[k + 1]) <= toleranceDb;
            const juce::Colour col = ! valid ? juce::Colour (0xffe5e7eb)
                                             : inside ? juce::Colour (0xff4ade80) : juce::Colour (0xfffbbf24);
            if (! open || col != runCol)
            {
                flush();
                run.clear();
                run.startNewSubPath (pt (k));
                runCol = col;
                open = true;
            }
            run.lineTo (pt (k + 1));
        }
        flush();
    }
    else
    {
        g.setColour (juce::Colours::grey);
        g.setFont (14.0f);
        g.drawText ("Reproduce audio para ver la curva del master", plot.toNearestInt(), juce::Justification::centred);
    }

    // Titulo
    g.setColour (juce::Colours::white.withAlpha (0.85f));
    g.setFont (13.0f);
    juce::String title = "5 \u00b7 Balance tonal  |  Referencia: " + NextLevelProcessor::genres[genre];
    if (genre == NextLevelProcessor::genres.size() - 1 && ! valid) title += " (aun sin captura)";
    g.drawText (title, 40, 2, getWidth() - 50, 18, juce::Justification::centredLeft);
}

//==============================================================================
void LoudnessPanel::paint (juce::Graphics& g)
{
    g.fillAll (juce::Colour (0xff12151a));
    auto b = getLocalBounds().reduced (8);
    b.removeFromBottom (34); // espacio para el boton de reinicio
    auto bars = b.removeFromRight (70);

    auto fmt = [] (float v) { return v <= -99.0f ? juce::String ("-inf") : juce::String (v, 1); };

    g.setColour (juce::Colours::white.withAlpha (0.85f));
    g.setFont (13.0f);
    g.drawText ("Medidores: LUFS y dB", b.removeFromTop (18), juce::Justification::centredLeft);

    auto row = [&] (const char* name, float v, juce::Colour c, const char* unit)
    {
        auto r = b.removeFromTop (34);
        g.setColour (juce::Colours::grey);
        g.setFont (12.0f);
        g.drawText (name, r.removeFromLeft (84), juce::Justification::centredLeft);
        g.drawText (unit, r.removeFromRight (36), juce::Justification::centredLeft);
        g.setColour (c);
        g.setFont (24.0f);
        g.drawText (fmt (v), r, juce::Justification::centredRight);
    };

    const float i = proc.meter.integrated.load();
    row ("Momentaneo", proc.meter.momentary.load(), juce::Colour (0xffe5e7eb), "LUFS");
    row ("Corto (3 s)", proc.meter.shortTerm.load(), juce::Colour (0xffe5e7eb), "LUFS");
    row ("Integrado", i, std::abs (i + 14.0f) <= 1.0f ? juce::Colour (0xff4ade80) : juce::Colour (0xffe5e7eb), "LUFS");
    row ("Pico", proc.meter.peakDb.load(), juce::Colour (0xffe5e7eb), "dBFS");

    // Barras de nivel L/R (-60 a 0 dB)
    auto barArea = bars.withTrimmedTop (4).withTrimmedBottom (16).toFloat();
    auto yOf = [&] (float db) { return barArea.getBottom() - barArea.getHeight() * juce::jlimit (0.0f, 1.0f, (db + 60.0f) / 60.0f); };

    g.setFont (10.0f);
    for (int d = 0; d >= -60; d -= 12)
    {
        g.setColour (juce::Colours::grey);
        g.drawText (juce::String (d), (int) barArea.getX(), (int) yOf ((float) d) - 6, 22, 12, juce::Justification::centredRight);
    }

    auto drawBar = [&] (float x, float db, const char* name)
    {
        juce::Rectangle<float> r (x, barArea.getY(), 18.0f, barArea.getHeight());
        g.setColour (juce::Colour (0xff2b3340));
        g.fillRoundedRectangle (r, 2.0f);
        g.setColour (db > -1.0f ? juce::Colour (0xffef4444) : db > -9.0f ? juce::Colour (0xfffbbf24) : juce::Colour (0xff4ade80));
        g.fillRoundedRectangle (r.withTop (yOf (db)), 2.0f);
        g.setColour (juce::Colours::grey);
        g.drawText (name, (int) x - 2, (int) barArea.getBottom() + 2, 22, 12, juce::Justification::centred);
    };
    drawBar (barArea.getX() + 26.0f, proc.meter.levelL.load(), "L");
    drawBar (barArea.getX() + 48.0f, proc.meter.levelR.load(), "R");
}

//==============================================================================
ProEqDisplay::ProEqDisplay (NextLevelProcessor& p, TonalDisplay& spectrum) : proc (p), spec (spectrum)
{
    startTimerHz (30);
}

juce::Rectangle<float> ProEqDisplay::plot() const
{
    return getLocalBounds().toFloat().withTrimmedLeft (36.0f).withTrimmedBottom (20.0f)
                                     .withTrimmedTop (24.0f).withTrimmedRight (12.0f);
}

float ProEqDisplay::freqToX (float f) const { auto p = plot(); return p.getX() + p.getWidth() * std::log10 (f / 20.0f) / 3.0f; }
float ProEqDisplay::xToFreq (float x) const { auto p = plot(); return 20.0f * std::pow (1000.0f, (x - p.getX()) / p.getWidth()); }
float ProEqDisplay::dbToY (float d) const   { auto p = plot(); return p.getBottom() - p.getHeight() * (d + 18.0f) / 36.0f; }
float ProEqDisplay::yToDb (float y) const   { auto p = plot(); return -18.0f + 36.0f * (p.getBottom() - y) / p.getHeight(); }

float ProEqDisplay::getP (int band, int kind) const
{
    return proc.apvts.getRawParameterValue (NextLevelProcessor::pqId (band, kind))->load();
}

void ProEqDisplay::setP (int band, int kind, float v)
{
    if (auto* prm = proc.apvts.getParameter (NextLevelProcessor::pqId (band, kind)))
        prm->setValueNotifyingHost (prm->convertTo0to1 (v));
}

juce::Point<float> ProEqDisplay::nodePos (int band) const
{
    const int type = (int) getP (band, 4);
    const float gain = type >= 3 ? 0.0f : getP (band, 2); // los cortes viven en la linea de 0 dB
    return { freqToX (getP (band, 1)), dbToY (gain) };
}

int ProEqDisplay::hitTest (juce::Point<float> pos) const
{
    int best = -1;
    float bestD = 12.0f;
    for (int b = 0; b < nb; ++b)
    {
        if (getP (b, 0) < 0.5f) continue;
        const float d = nodePos (b).getDistanceFrom (pos);
        if (d <= bestD) { bestD = d; best = b; }
    }
    return best;
}

void ProEqDisplay::endGestures()
{
    if (dragging < 0) return;
    for (int k : { 1, 2 })
        if (auto* prm = proc.apvts.getParameter (NextLevelProcessor::pqId (dragging, k)))
            prm->endChangeGesture();
    dragging = -1;
}

void ProEqDisplay::mouseDown (const juce::MouseEvent& e)
{
    const int hit = hitTest (e.position);
    selected = hit;

    if (hit < 0) return;

    if (e.mods.isPopupMenu())
    {
        juce::PopupMenu m;
        const int cur = (int) getP (hit, 4);
        const char* names[5] = { "Campana", "Shelf de graves", "Shelf de agudos", "Corte de graves", "Corte de agudos" };
        for (int i = 0; i < 5; ++i) m.addItem (i + 1, names[i], true, i == cur);
        juce::Component::SafePointer<ProEqDisplay> safe (this);
        m.showMenuAsync (juce::PopupMenu::Options(), [safe, hit] (int r)
        {
            if (safe != nullptr && r > 0) safe->setP (hit, 4, (float) (r - 1));
        });
        return;
    }

    dragging = hit;
    for (int k : { 1, 2 })
        if (auto* prm = proc.apvts.getParameter (NextLevelProcessor::pqId (dragging, k)))
            prm->beginChangeGesture();
}

void ProEqDisplay::mouseDrag (const juce::MouseEvent& e)
{
    if (dragging < 0) return;
    setP (dragging, 1, juce::jlimit (20.0f, 20000.0f, xToFreq (e.position.x)));
    if ((int) getP (dragging, 4) < 3)
        setP (dragging, 2, juce::jlimit (-18.0f, 18.0f, yToDb (e.position.y)));
}

void ProEqDisplay::mouseUp (const juce::MouseEvent&) { endGestures(); }

void ProEqDisplay::mouseDoubleClick (const juce::MouseEvent& e)
{
    endGestures();
    const int hit = hitTest (e.position);
    if (hit >= 0)
    {
        setP (hit, 0, 0.0f); // quitar banda
        selected = -1;
        return;
    }

    for (int b = 0; b < nb; ++b) // agregar en la primera banda libre
    {
        if (getP (b, 0) > 0.5f) continue;
        setP (b, 4, 0.0f);
        setP (b, 3, 1.0f);
        setP (b, 1, juce::jlimit (20.0f, 20000.0f, xToFreq (e.position.x)));
        setP (b, 2, juce::jlimit (-18.0f, 18.0f, yToDb (e.position.y)));
        setP (b, 0, 1.0f);
        selected = b;
        return;
    }
}

void ProEqDisplay::mouseWheelMove (const juce::MouseEvent& e, const juce::MouseWheelDetails& w)
{
    int b = hitTest (e.position);
    if (b < 0) b = selected;
    if (b < 0 || getP (b, 0) < 0.5f) return;
    selected = b;
    setP (b, 3, juce::jlimit (0.1f, 18.0f, getP (b, 3) * std::exp (w.deltaY * 0.8f)));
}

void ProEqDisplay::paint (juce::Graphics& g)
{
    g.fillAll (juce::Colour (0xff101216));
    const auto pl = plot();
    const double sr = proc.getSampleRate() > 0.0 ? proc.getSampleRate() : 44100.0;

    // Rejilla
    g.setFont (11.0f);
    for (float d = -18.0f; d <= 18.01f; d += 6.0f)
    {
        g.setColour (juce::Colours::white.withAlpha (d == 0.0f ? 0.18f : 0.07f));
        g.drawHorizontalLine ((int) dbToY (d), pl.getX(), pl.getRight());
        g.setColour (juce::Colours::grey);
        g.drawText ((d > 0 ? "+" : "") + juce::String ((int) d), 0, (int) dbToY (d) - 7, 32, 14, juce::Justification::centredRight);
    }
    const struct { float f; const char* t; } marks[] = { { 20, "20" }, { 50, "50" }, { 100, "100" }, { 200, "200" }, { 500, "500" },
                                                          { 1000, "1k" }, { 2000, "2k" }, { 5000, "5k" }, { 10000, "10k" }, { 20000, "20k" } };
    for (auto& m : marks)
    {
        g.setColour (juce::Colours::white.withAlpha (0.07f));
        g.drawVerticalLine ((int) freqToX (m.f), pl.getY(), pl.getBottom());
        g.setColour (juce::Colours::grey);
        g.drawText (m.t, (int) freqToX (m.f) - 20, (int) pl.getBottom() + 4, 40, 14, juce::Justification::centred);
    }

    // Espectro relativo (misma medicion del balance tonal, en bandas de 1/3 de octava)
    if (spec.hasSpectrum())
    {
        juce::Path sp;
        const auto& cv = spec.fineCurve();
        const auto& ce = spec.fineFreqs();
        sp.startNewSubPath (freqToX (ce[0]), pl.getBottom());
        for (size_t b = 0; b < cv.size(); ++b)
        {
            const float v = cv[b] + 3.0f * std::log2 (ce[b] / 1000.0f) - 9.0f;
            sp.lineTo (freqToX (ce[b]), dbToY (juce::jlimit (-18.0f, 18.0f, v)));
        }
        sp.lineTo (freqToX (ce[cv.size() - 1]), pl.getBottom());
        sp.closeSubPath();
        g.setColour (juce::Colours::white.withAlpha (0.07f));
        g.fillPath (sp);
    }

    // Curva de respuesta del EQ (suma de las bandas activas)
    std::vector<juce::dsp::IIR::Coefficients<float>::Ptr> coeffs;
    for (int b = 0; b < nb; ++b)
        if (getP (b, 0) > 0.5f)
            coeffs.push_back (NextLevelProcessor::makePqCoeffs ((int) getP (b, 4), sr, getP (b, 1), getP (b, 2), getP (b, 3)));

    juce::Path curve;
    for (float x = pl.getX(); x <= pl.getRight(); x += 2.0f)
    {
        const double f = (double) xToFreq (x);
        double db = 0.0;
        for (auto& c : coeffs)
            db += 20.0 * std::log10 (juce::jmax (1.0e-6, c->getMagnitudeForFrequency (f, sr)));
        const float y = dbToY (juce::jlimit (-18.0f, 18.0f, (float) db));
        x == pl.getX() ? curve.startNewSubPath (x, y) : curve.lineTo (x, y);
    }
    juce::Path fill (curve);
    fill.lineTo (pl.getRight(), dbToY (0.0f));
    fill.lineTo (pl.getX(), dbToY (0.0f));
    fill.closeSubPath();
    g.setColour (juce::Colour (0xfffacc15).withAlpha (0.14f));
    g.fillPath (fill);
    g.setColour (juce::Colour (0xfffacc15));
    g.strokePath (curve, juce::PathStrokeType (2.0f));

    // Nodos
    static const juce::uint32 cols[8] = { 0xffff6b6b, 0xfffbbf24, 0xff4ade80, 0xff22d3ee,
                                          0xff60a5fa, 0xffa78bfa, 0xfff472b6, 0xfffb923c };
    for (int b = 0; b < nb; ++b)
    {
        if (getP (b, 0) < 0.5f) continue;
        const auto pos = nodePos (b);
        const float r = b == selected ? 9.0f : 7.0f;
        g.setColour (juce::Colour (cols[b]));
        g.fillEllipse (pos.x - r, pos.y - r, 2 * r, 2 * r);
        g.setColour (juce::Colour (0xff101216));
        g.setFont (11.0f);
        g.drawText (juce::String (b + 1), (int) pos.x - 8, (int) pos.y - 7, 16, 14, juce::Justification::centred);
    }

    // Titulo y ayuda
    g.setColour (juce::Colours::white.withAlpha (0.85f));
    g.setFont (13.0f);
    g.drawText ("3 · EQ grafico (estilo Pro-Q)", 40, 3, 260, 18, juce::Justification::centredLeft);

    juce::String info = "Doble clic: agregar/quitar | Rueda: Q | Clic der.: tipo";
    if (selected >= 0 && getP (selected, 0) > 0.5f)
    {
        static const char* tn[5] = { "Campana", "Shelf graves", "Shelf agudos", "Corte graves", "Corte agudos" };
        info = "Banda " + juce::String (selected + 1) + "  " + tn[(int) getP (selected, 4)]
               + "  " + juce::String ((int) std::round (getP (selected, 1))) + " Hz"
               + "  " + juce::String (getP (selected, 2), 1) + " dB"
               + "  Q " + juce::String (getP (selected, 3), 2);
    }
    g.setColour (juce::Colours::grey);
    g.setFont (11.0f);
    g.drawText (info, 230, 3, getWidth() - 230 - 176, 18, juce::Justification::centredRight);
}

//==============================================================================
//==============================================================================
RackLookAndFeel::RackLookAndFeel()
{
    setColour (juce::Slider::textBoxTextColourId,        juce::Colour (0xfff3f6fa));
    setColour (juce::Slider::textBoxBackgroundColourId,  juce::Colour (0xff0c0e12));
    setColour (juce::Slider::textBoxOutlineColourId,     juce::Colours::transparentBlack);
    setColour (juce::Label::textColourId,                juce::Colour (0xffe9eef5));
    setColour (juce::ComboBox::textColourId,             juce::Colour (0xfff1f5f9));
    setColour (juce::ComboBox::backgroundColourId,       juce::Colour (0xff0c0e12));
    setColour (juce::PopupMenu::backgroundColourId,      juce::Colour (0xff141a22));
    setColour (juce::TextButton::textColourOffId,        juce::Colour (0xfff1f5f9));
    setColour (juce::TextButton::textColourOnId,         juce::Colour (0xfff1f5f9));
    setColour (juce::ToggleButton::textColourId,         juce::Colour (0xffeaf2fb));
}

void RackLookAndFeel::drawRotarySlider (juce::Graphics& g, int x, int y, int w, int h, float pos, float a0, float a1, juce::Slider& s)
{
    const auto accent = s.findColour (juce::Slider::rotarySliderFillColourId);
    const auto c = juce::Rectangle<float> ((float) x, (float) y, (float) w, (float) h).getCentre();
    const float R = (float) juce::jmin (w, h) * 0.5f - 2.0f;
    const float ang = a0 + pos * (a1 - a0);
    auto pt = [&] (float r, float a) { return juce::Point<float> (c.x + r * std::sin (a), c.y - r * std::cos (a)); };

    // pozo oscuro
    g.setColour (juce::Colour (0xff090b0e));
    g.fillEllipse (c.x - R, c.y - R, 2 * R, 2 * R);
    g.setColour (juce::Colour (0xff2c333c));
    g.drawEllipse (c.x - R, c.y - R, 2 * R, 2 * R, 1.2f);

    // marcas de escala
    g.setColour (juce::Colours::white.withAlpha (0.5f));
    for (int i = 0; i <= 10; ++i)
    {
        const float a = a0 + (a1 - a0) * (float) i / 10.0f;
        g.drawLine (juce::Line<float> (pt (R * 0.80f, a), pt (R * 0.93f, a)), 1.2f);
    }

    // arco de valor (color de la seccion)
    juce::Path arc;
    arc.addCentredArc (c.x, c.y, R * 0.86f, R * 0.86f, 0.0f, a0, ang, true);
    g.setColour (accent);
    g.strokePath (arc, juce::PathStrokeType (2.2f));

    // perilla
    const float kr = R * 0.66f;
    g.setGradientFill (juce::ColourGradient (juce::Colour (0xff59606b), c.x - kr * 0.4f, c.y - kr * 0.6f,
                                             juce::Colour (0xff14171b), c.x + kr * 0.8f, c.y + kr * 0.9f, true));
    g.fillEllipse (c.x - kr, c.y - kr, 2 * kr, 2 * kr);
    g.setColour (juce::Colours::black.withAlpha (0.7f));
    g.drawEllipse (c.x - kr, c.y - kr, 2 * kr, 2 * kr, 1.3f);

    // aguja
    juce::Path needle;
    needle.addLineSegment (juce::Line<float> (pt (kr * 0.12f, ang), pt (kr * 0.95f, ang)), 0.0f);
    g.setColour (juce::Colour (0xfff4f6f8));
    g.strokePath (needle, juce::PathStrokeType (3.2f, juce::PathStrokeType::curved, juce::PathStrokeType::rounded));
}

void RackLookAndFeel::drawLinearSlider (juce::Graphics& g, int x, int y, int w, int h, float sliderPos, float minPos, float maxPos,
                                        juce::Slider::SliderStyle style, juce::Slider& s)
{
    if (style != juce::Slider::LinearVertical)
    {
        LookAndFeel_V4::drawLinearSlider (g, x, y, w, h, sliderPos, minPos, maxPos, style, s);
        return;
    }

    const auto accent = s.findColour (juce::Slider::trackColourId);
    const float cx = (float) x + (float) w * 0.5f;
    const float top = juce::jmin (minPos, maxPos), bot = juce::jmax (minPos, maxPos);

    // ranura hundida
    g.setColour (juce::Colour (0xff07090c));
    g.fillRoundedRectangle (cx - 4.0f, top - 6.0f, 8.0f, bot - top + 12.0f, 3.0f);

    // marcas laterales
    g.setColour (juce::Colours::white.withAlpha (0.45f));
    for (int i = 0; i <= 8; ++i)
    {
        const float ty = top + (bot - top) * (float) i / 8.0f;
        g.drawLine (cx - 12.0f, ty, cx - 7.0f, ty, 1.0f);
        g.drawLine (cx + 7.0f, ty, cx + 12.0f, ty, 1.0f);
    }

    // tramo activo (desde el cero si el rango es bipolar)
    const double mn = s.getMinimum(), mx = s.getMaximum();
    const float zeroY = (mn < 0.0 && mx > 0.0) ? (float) juce::jmap (0.0, mn, mx, (double) bot, (double) top) : bot;
    g.setColour (accent.withAlpha (0.9f));
    g.fillRoundedRectangle (cx - 1.5f, juce::jmin (zeroY, sliderPos), 3.0f, std::abs (zeroY - sliderPos), 1.5f);

    // tapa metalica
    juce::Rectangle<float> cap (cx - 15.0f, sliderPos - 7.5f, 30.0f, 15.0f);
    g.setGradientFill (juce::ColourGradient (juce::Colour (0xffe3e7ec), 0.0f, cap.getY(),
                                             juce::Colour (0xff8a919b), 0.0f, cap.getBottom(), false));
    g.fillRoundedRectangle (cap, 3.0f);
    g.setColour (juce::Colours::black.withAlpha (0.7f));
    g.drawRoundedRectangle (cap, 3.0f, 1.0f);
    g.setColour (juce::Colour (0xff23272d));
    g.drawLine (cap.getX() + 4.0f, cap.getCentreY(), cap.getRight() - 4.0f, cap.getCentreY(), 2.0f);
}

void RackLookAndFeel::drawToggleButton (juce::Graphics& g, juce::ToggleButton& b, bool, bool)
{
    const float d = 12.0f;
    auto r = b.getLocalBounds().toFloat();
    juce::Rectangle<float> led (r.getX() + 3.0f, r.getCentreY() - d * 0.5f, d, d);
    const auto col = b.findColour (juce::ToggleButton::tickColourId);

    g.setColour (juce::Colour (0xff090b0e));
    g.fillEllipse (led.expanded (2.0f));
    if (b.getToggleState())
    {
        g.setColour (col.withAlpha (0.25f));
        g.fillEllipse (led.expanded (5.0f));
        g.setGradientFill (juce::ColourGradient (col.brighter (0.8f), led.getCentreX(), led.getCentreY(),
                                                 col.darker (0.2f), led.getRight(), led.getBottom(), true));
        g.fillEllipse (led);
    }
    else
    {
        g.setColour (col.darker (0.9f));
        g.fillEllipse (led);
    }
    g.setColour (b.findColour (juce::ToggleButton::textColourId));
    g.setFont (13.0f);
    g.drawText (b.getButtonText(), r.withTrimmedLeft (d + 10.0f).toNearestInt(), juce::Justification::centredLeft);
}

void RackLookAndFeel::drawComboBox (juce::Graphics& g, int w, int h, bool, int, int, int, int, juce::ComboBox&)
{
    juce::Rectangle<float> r (0.0f, 0.0f, (float) w, (float) h);
    g.setColour (juce::Colour (0xff0c0e12));
    g.fillRoundedRectangle (r, 4.0f);
    g.setColour (juce::Colour (0xff3b4552));
    g.drawRoundedRectangle (r.reduced (0.5f), 4.0f, 1.0f);

    juce::Path arrow;
    const float ax = (float) w - 14.0f, ay = (float) h * 0.5f;
    arrow.addTriangle (ax - 4.0f, ay - 2.0f, ax + 4.0f, ay - 2.0f, ax, ay + 3.0f);
    g.setColour (juce::Colour (0xffc7ced8));
    g.fillPath (arrow);
}

void RackLookAndFeel::drawButtonBackground (juce::Graphics& g, juce::Button& b, const juce::Colour&, bool highlighted, bool down)
{
    auto r = b.getLocalBounds().toFloat().reduced (0.5f);
    g.setGradientFill (juce::ColourGradient (juce::Colour (down ? 0xff1a1d22 : 0xff3c434d), 0.0f, r.getY(),
                                             juce::Colour (down ? 0xff2a3038 : 0xff1a1d22), 0.0f, r.getBottom(), false));
    g.fillRoundedRectangle (r, 4.0f);
    if (highlighted)
    {
        g.setColour (juce::Colours::white.withAlpha (0.07f));
        g.fillRoundedRectangle (r, 4.0f);
    }
    g.setColour (juce::Colour (0xff0b0d10));
    g.drawRoundedRectangle (r, 4.0f, 1.0f);
}

NextLevelEditor::NextLevelEditor (NextLevelProcessor& p)
    : AudioProcessorEditor (&p), proc (p), tonal (p), proEq (p, tonal), loudness (p)
{
    laf.setColour (juce::Slider::rotarySliderFillColourId,    juce::Colour (0xff22d3ee));
    laf.setColour (juce::Slider::rotarySliderOutlineColourId, juce::Colour (0xff3a4352));
    laf.setColour (juce::Slider::thumbColourId,               juce::Colour (0xffe5e7eb));
    laf.setColour (juce::Slider::trackColourId,               juce::Colour (0xff22d3ee));
    laf.setColour (juce::Slider::backgroundColourId,          juce::Colour (0xff3a4352));
    laf.setColour (juce::Slider::textBoxOutlineColourId,      juce::Colours::transparentBlack);
    setLookAndFeel (&laf);

    canvas.onPaint = [this] (juce::Graphics& g) { paintCanvas (g); };
    addAndMakeVisible (canvas);
    setResizable (true, true);
    setResizeLimits (480, 405, 1440, 1215);
    getConstrainer()->setFixedAspectRatio (960.0 / 810.0);
    setSize (672, 567); // 70 % del tamano de diseno; se puede agrandar o achicar arrastrando la esquina

    canvas.addAndMakeVisible (tonal);
    canvas.addAndMakeVisible (proEq);
    canvas.addAndMakeVisible (loudness);

    genreLabel.setText ("Referencia:", juce::dontSendNotification);
    canvas.addAndMakeVisible (genreLabel);
    genreBox.addItemList (NextLevelProcessor::genres, 1);
    canvas.addAndMakeVisible (genreBox);
    genreAtt = std::make_unique<juce::AudioProcessorValueTreeState::ComboBoxAttachment> (proc.apvts, "genre", genreBox);

    captureButton.onClick   = [this] { tonal.captureReference(); };
    resetButton.onClick     = [this] { tonal.resetAverage(); };
    resetLufsButton.onClick = [this] { proc.meter.resetRequested = true; };
    canvas.addAndMakeVisible (captureButton);
    canvas.addAndMakeVisible (resetButton);
    canvas.addAndMakeVisible (resetLufsButton);

    canvas.addAndMakeVisible (eqToggle);
    eqAtt = std::make_unique<juce::AudioProcessorValueTreeState::ButtonAttachment> (proc.apvts, "eqOn", eqToggle);

    // 1 - Input y EQ estilo API 560
    addControl (inputCtl, "input", "Input", juce::Slider::LinearVertical);
    for (size_t i = 0; i < eqBands.size(); ++i)
        addControl (eqBands[i], NextLevelProcessor::eqIds[i], NextLevelProcessor::eqLabels[i], juce::Slider::LinearVertical);

    // 2 - Compresor, saturacion y EQ sencillo
    static const char* dynIds[4]   = { "comp", "sat", "low", "high" };
    static const char* dynNames[4] = { "Compresion", "Saturacion", "Graves", "Agudos" };
    for (size_t i = 0; i < dyn.size(); ++i)
        addControl (dyn[i], dynIds[i], dynNames[i], juce::Slider::RotaryHorizontalVerticalDrag, juce::Slider::TextBoxRight);

    // 4 - Salida
    addControl (out[0], "width",   "Ancho",    juce::Slider::RotaryHorizontalVerticalDrag);
    addControl (out[1], "loud",    "Loudness", juce::Slider::LinearVertical);
    addControl (out[2], "ceiling", "Techo",    juce::Slider::LinearVertical);
    addControl (out[3], "target",  "Objetivo", juce::Slider::RotaryHorizontalVerticalDrag);

    canvas.addAndMakeVisible (autoToggle);
    autoAtt = std::make_unique<juce::AudioProcessorValueTreeState::ButtonAttachment> (proc.apvts, "auto", autoToggle);
    out[1].label.setFont (juce::Font (juce::FontOptions (12.0f)));

    // Colores por seccion
    const juce::Colour amber (0xfffbbf24), pink (0xfff472b6), violet (0xffa78bfa);
    auto tint = [] (Control& c, juce::Colour col)
    {
        c.slider.setColour (juce::Slider::rotarySliderFillColourId, col);
        c.slider.setColour (juce::Slider::trackColourId, col);
        c.slider.setColour (juce::Slider::thumbColourId, col.brighter (0.6f));
        c.label.setColour (juce::Label::textColourId, juce::Colour (0xffe9eef5));
    };
    tint (inputCtl, amber);
    for (auto& c : eqBands) tint (c, amber);
    for (auto& c : dyn)     tint (c, pink);
    for (auto& c : out)     tint (c, violet);
    eqToggle.setColour (juce::ToggleButton::tickColourId, amber);
    autoToggle.setColour (juce::ToggleButton::tickColourId, violet);
    startTimerHz (5);

    // Presets: uno para toda la cadena y uno por seccion
    presetLabel.setText ("Preset:", juce::dontSendNotification);
    canvas.addAndMakeVisible (presetLabel);

    auto setupBox = [this] (juce::ComboBox& box, const juce::StringArray& names, std::function<void (int)> onPick)
    {
        box.addItemList (names, 1);
        box.setTextWhenNothingSelected ("Preset...");
        box.onChange = [&box, onPick] { const int id = box.getSelectedId(); if (id > 0) onPick (id - 1); };
        canvas.addAndMakeVisible (box);
    };
    setupBox (presetBox,    Presets::fullNames, [this] (int i) { Presets::apply (proc.apvts, Presets::full (i)); });
    setupBox (apiPresetBox, Presets::apiNames,  [this] (int i) { Presets::apply (proc.apvts, Presets::api (i)); });
    setupBox (dynPresetBox, Presets::dynNames,  [this] (int i) { Presets::apply (proc.apvts, Presets::dyn (i)); });
    setupBox (proPresetBox, Presets::proNames,  [this] (int i) { Presets::apply (proc.apvts, Presets::pro (i)); });
}

void NextLevelEditor::timerCallback()
{
    const bool autoOn = proc.apvts.getRawParameterValue ("auto")->load() > 0.5f;
    out[1].label.setText (autoOn ? "Auto " + juce::String (proc.autoGainDb.load(), 1) : juce::String ("Loudness"),
                          juce::dontSendNotification);
}

void NextLevelEditor::addControl (Control& c, const juce::String& id, const juce::String& name,
                                  juce::Slider::SliderStyle style, juce::Slider::TextEntryBoxPosition box)
{
    c.slider.setSliderStyle (style);
    c.slider.setTextBoxStyle (box, false, 62, 18);
    c.label.setText (name, juce::dontSendNotification);
    c.label.setJustificationType (juce::Justification::centred);
    canvas.addAndMakeVisible (c.slider);
    canvas.addAndMakeVisible (c.label);
    c.att = std::make_unique<juce::AudioProcessorValueTreeState::SliderAttachment> (proc.apvts, id, c.slider);
}

void NextLevelEditor::paint (juce::Graphics& g)
{
    g.fillAll (juce::Colour (0xff1b1f26));
}

void NextLevelEditor::paintCanvas (juce::Graphics& g)
{
    // Entorno oscuro + placa frontal azul acero
    g.fillAll (juce::Colour (0xff07090c));
    const juce::Rectangle<float> plate (3.0f, 3.0f, 954.0f, 804.0f);
    g.setGradientFill (juce::ColourGradient (juce::Colour (0xff2f6aa8), 0.0f, plate.getY(),
                                             juce::Colour (0xff1c4a7c), 0.0f, plate.getBottom(), false));
    g.fillRoundedRectangle (plate, 6.0f);
    g.setColour (juce::Colours::white.withAlpha (0.2f));
    g.drawLine (plate.getX() + 8.0f, plate.getY() + 1.0f, plate.getRight() - 8.0f, plate.getY() + 1.0f, 1.0f);
    g.setColour (juce::Colours::black.withAlpha (0.55f));
    g.drawRoundedRectangle (plate, 6.0f, 1.5f);

    auto screw = [&] (float x, float y)
    {
        g.setColour (juce::Colour (0xff0b1a2b));
        g.fillEllipse (x - 6.0f, y - 6.0f, 12.0f, 12.0f);
        g.setGradientFill (juce::ColourGradient (juce::Colour (0xffd3d8df), x - 3.0f, y - 3.0f,
                                                 juce::Colour (0xff6b717b), x + 4.0f, y + 4.0f, false));
        g.fillEllipse (x - 5.0f, y - 5.0f, 10.0f, 10.0f);
        g.setColour (juce::Colour (0xff2b2f36));
        g.drawLine (x - 3.5f, y + 1.5f, x + 3.5f, y - 1.5f, 1.6f);
    };
    screw (12.0f, 12.0f);  screw (948.0f, 12.0f);
    screw (12.0f, 798.0f); screw (948.0f, 798.0f);

    // Titulo grabado
    g.setColour (juce::Colours::black.withAlpha (0.45f));
    g.setFont (juce::Font (juce::FontOptions (22.0f, juce::Font::bold)));
    g.drawText ("NEXT LEVEL ESSENTIAL", 29, 13, 330, 30, juce::Justification::centredLeft);
    g.setColour (juce::Colour (0xfff4f8fc));
    g.drawText ("NEXT LEVEL ESSENTIAL", 28, 12, 330, 30, juce::Justification::centredLeft);

    g.setColour (juce::Colours::white.withAlpha (0.55f));
    g.setFont (12.0f);
    g.drawText ("EQ API > Comp/Sat > EQ grafico > Salida > Balance", 650, 10, 270, 30, juce::Justification::centredRight);

    // Modulos
    struct P { juce::Rectangle<int>* r; juce::uint32 c; const char* title; };
    const P panels[] = { { &areaA,   0xfffbbf24, "1 · EQ estilo API 560 (+/-12 dB)" },
                         { &areaB,   0xfff472b6, "2 · Compresor, saturacion y EQ sencillo" },
                         { &areaOut, 0xffa78bfa, "4 · Salida" } };
    for (auto& p : panels)
    {
        auto rf = p.r->toFloat();
        g.setGradientFill (juce::ColourGradient (juce::Colour (0xff1d4a78), 0.0f, rf.getY(),
                                                 juce::Colour (0xff133456), 0.0f, rf.getBottom(), false));
        g.fillRoundedRectangle (rf, 6.0f);
        g.setColour (juce::Colours::white.withAlpha (0.15f));
        g.drawLine (rf.getX() + 6.0f, rf.getY() + 0.5f, rf.getRight() - 6.0f, rf.getY() + 0.5f, 1.0f);
        g.setColour (juce::Colours::black.withAlpha (0.5f));
        g.drawRoundedRectangle (rf, 6.0f, 1.2f);

        g.setColour (juce::Colour (p.c));
        g.fillRoundedRectangle (rf.getX() + 10.0f, rf.getY() + 7.0f, 3.0f, 13.0f, 1.5f);
        g.setColour (juce::Colour (0xffeaf2fb));
        g.setFont (juce::Font (juce::FontOptions (13.0f, juce::Font::bold)));
        g.drawText (p.title, p.r->getX() + 20, p.r->getY() + 4, 330, 18, juce::Justification::centredLeft);
    }

    // Marcos hundidos para las pantallas
    for (juce::Component* c : { (juce::Component*) &tonal, (juce::Component*) &proEq, (juce::Component*) &loudness })
    {
        auto bz = c->getBounds().toFloat().expanded (4.0f);
        g.setColour (juce::Colour (0xff05070a));
        g.fillRoundedRectangle (bz, 7.0f);
        g.setColour (juce::Colour (0xff4a86c4).withAlpha (0.55f));
        g.drawRoundedRectangle (bz, 7.0f, 1.0f);
    }
}

void NextLevelEditor::resized()
{
    const float scale = (float) getWidth() / 960.0f;
    canvas.setTransform (juce::AffineTransform::scale (scale));
    canvas.setBounds (0, 0, 960, 810);

    auto r = juce::Rectangle<int> (0, 0, 960, 810).reduced (12);
    r.removeFromTop (38);

    areaA = r.removeFromTop (140);  r.removeFromTop (8);
    areaB = r.removeFromTop (120);  r.removeFromTop (8);
    auto rowC = r.removeFromTop (250);  r.removeFromTop (8);
    auto rowD = r;

    // 1 - Input + EQ API
    eqToggle.setBounds (areaA.getRight() - 112, areaA.getY() + 2, 104, 20);
    {
        auto e = areaA.reduced (10);
        e.removeFromTop (20);
        const int w = e.getWidth() / 11;
        auto place = [&] (Control& c)
        {
            auto cell = e.removeFromLeft (w);
            c.label.setBounds (cell.removeFromTop (16));
            c.slider.setBounds (cell);
        };
        place (inputCtl);
        for (auto& c : eqBands) place (c);
    }

    // 2 - Compresor, saturacion, graves, agudos
    {
        auto e = areaB.reduced (10);
        e.removeFromTop (20);
        const int w = e.getWidth() / 4;
        for (auto& c : dyn)
        {
            auto cell = e.removeFromLeft (w);
            c.label.setBounds (cell.removeFromTop (16));
            c.slider.setBounds (cell);
        }
    }

    // 3 - EQ grafico + 4 - Salida
    proEq.setBounds (rowC.removeFromLeft (660));
    rowC.removeFromLeft (8);
    areaOut = rowC;
    autoToggle.setBounds (areaOut.getRight() - 68, areaOut.getY() + 2, 62, 20);
    {
        auto e = areaOut.reduced (8);
        e.removeFromTop (20);
        const int w = e.getWidth() / (int) out.size();
        for (auto& c : out)
        {
            auto cell = e.removeFromLeft (w);
            c.label.setBounds (cell.removeFromTop (16));
            c.slider.setBounds (cell);
        }
    }

    // 5 - Balance tonal + medidores LUFS/dB (al final de la cadena)
    auto lufs = rowD.removeFromRight (338);
    rowD.removeFromRight (8);
    loudness.setBounds (lufs);
    resetLufsButton.setBounds (lufs.removeFromBottom (30).reduced (8, 2));

    auto tb = rowD.removeFromTop (28);
    genreLabel.setBounds (tb.removeFromLeft (80));
    genreBox.setBounds (tb.removeFromLeft (150));
    tb.removeFromLeft (8);
    captureButton.setBounds (tb.removeFromLeft (150));
    tb.removeFromLeft (6);
    resetButton.setBounds (tb.removeFromLeft (120));
    rowD.removeFromTop (2);
    tonal.setBounds (rowD);

    // Presets
    presetLabel.setBounds (350, 12, 62, 26);
    presetBox.setBounds (414, 12, 230, 26);
    apiPresetBox.setBounds (areaA.getRight() - 112 - 168, areaA.getY() + 2, 160, 20);
    dynPresetBox.setBounds (areaB.getRight() - 172, areaB.getY() + 2, 160, 20);
    proPresetBox.setBounds (proEq.getRight() - 172, proEq.getY() + 2, 160, 20);
}

juce::AudioProcessorEditor* NextLevelProcessor::createEditor()
{
    return new NextLevelEditor (*this);
}
