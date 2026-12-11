#pragma once
#include <juce_audio_processors/juce_audio_processors.h>
#include <juce_dsp/juce_dsp.h>
#include <array>
#include <atomic>
#include "Presets.h"

// Medidor de sonoridad ITU-R BS.1770 (K-weighting): momentaneo (400 ms), corto plazo (3 s) e integrado con compuerta.
struct LoudnessMeter
{
    struct Biquad
    {
        double b0 = 1, b1 = 0, b2 = 0, a1 = 0, a2 = 0, z1 = 0, z2 = 0;
        double process (double x) { const double y = b0 * x + z1; z1 = b1 * x - a1 * y + z2; z2 = b2 * x - a2 * y; return y; }
    };

    std::atomic<float> momentary { -100.0f }, shortTerm { -100.0f }, integrated { -100.0f }, peakDb { -100.0f };
    std::atomic<float> levelL { -100.0f }, levelR { -100.0f };
    std::atomic<bool> resetRequested { false };

    void prepare (double sr)
    {
        const double pi = juce::MathConstants<double>::pi;
        {
            const double f0 = 1681.974450955533, G = 3.999843853973347, Q = 0.7071752369554196;
            const double K = std::tan (pi * f0 / sr), Vh = std::pow (10.0, G / 20.0), Vb = std::pow (Vh, 0.4996667741545416);
            const double a0 = 1.0 + K / Q + K * K;
            for (auto& f : shelf)
            {
                f.b0 = (Vh + Vb * K / Q + K * K) / a0;  f.b1 = 2.0 * (K * K - Vh) / a0;  f.b2 = (Vh - Vb * K / Q + K * K) / a0;
                f.a1 = 2.0 * (K * K - 1.0) / a0;        f.a2 = (1.0 - K / Q + K * K) / a0;
            }
        }
        {
            const double f0 = 38.13547087602444, Q = 0.5003270373238773;
            const double K = std::tan (pi * f0 / sr);
            const double a0 = 1.0 + K / Q + K * K;
            for (auto& f : hp)
            {
                f.b0 = 1.0; f.b1 = -2.0; f.b2 = 1.0;
                f.a1 = 2.0 * (K * K - 1.0) / a0;  f.a2 = (1.0 - K / Q + K * K) / a0;
            }
        }
        srD = sr;
        blockLen = juce::jmax (1, (int) std::round (sr * 0.1));
        reset();
    }

    void process (const float* l, const float* r, int n)
    {
        if (resetRequested.exchange (false)) reset();
        float mL = 0.0f, mR = 0.0f;

        for (int i = 0; i < n; ++i)
        {
            peakLin = juce::jmax (peakLin, std::abs (l[i]), std::abs (r[i]));
            mL = juce::jmax (mL, std::abs (l[i]));
            mR = juce::jmax (mR, std::abs (r[i]));
            const double yl = hp[0].process (shelf[0].process ((double) l[i]));
            const double yr = hp[1].process (shelf[1].process ((double) r[i]));
            acc += yl * yl + yr * yr;
            if (++cnt >= blockLen)
            {
                endBlock (acc / (double) cnt);
                acc = 0.0;
                cnt = 0;
            }
        }
        peakDb.store (juce::Decibels::gainToDecibels (peakLin, -100.0f));

        const float dec = std::exp (-(float) n / (0.3f * (float) srD)); // caida ~300 ms
        holdL = juce::jmax (mL, holdL * dec);
        holdR = juce::jmax (mR, holdR * dec);
        levelL.store (juce::Decibels::gainToDecibels (holdL, -100.0f));
        levelR.store (juce::Decibels::gainToDecibels (holdR, -100.0f));
    }

private:
    static constexpr int ringSize = 30, numBins = 1000;
    Biquad shelf[2], hp[2];
    double acc = 0.0, ring[ringSize] {}, sums[numBins] {};
    int cnt = 0, blockLen = 4800, ringPos = 0, blocks = 0;
    double counts[numBins] {};
    float peakLin = 0.0f, holdL = 0.0f, holdR = 0.0f;
    double srD = 48000.0;

    static double toLufs (double e) { return e > 1.0e-10 ? -0.691 + 10.0 * std::log10 (e) : -100.0; }

    double average (int k) const
    {
        double s = 0.0;
        for (int j = 0; j < k; ++j) s += ring[(ringPos - 1 - j + 2 * ringSize) % ringSize];
        return s / (double) k;
    }

    void endBlock (double e)
    {
        ring[ringPos] = e;
        ringPos = (ringPos + 1) % ringSize;
        ++blocks;

        if (blocks >= 4)
        {
            const double e4 = average (4);
            const double l = toLufs (e4);
            momentary.store ((float) l);
            if (l > -70.0)
            {
                const int bin = juce::jlimit (0, numBins - 1, (int) std::floor ((l + 70.0) / 0.1));
                counts[bin] += 1.0;
                sums[bin] += e4;
            }
        }
        if (blocks >= ringSize) shortTerm.store ((float) toLufs (average (ringSize)));

        double absSum = 0.0, absCount = 0.0;
        for (int b = 0; b < numBins; ++b) { absSum += sums[b]; absCount += counts[b]; }
        if (absCount > 0.0)
        {
            const double relThr = toLufs (absSum / absCount) - 10.0;
            double s = 0.0, c = 0.0;
            for (int b = 0; b < numBins; ++b)
                if (-70.0 + 0.1 * b >= relThr) { s += sums[b]; c += counts[b]; }
            integrated.store (c > 0.0 ? (float) toLufs (s / c) : -100.0f);
        }
    }

    void reset()
    {
        for (auto& f : shelf) f.z1 = f.z2 = 0.0;
        for (auto& f : hp)    f.z1 = f.z2 = 0.0;
        acc = 0.0; cnt = 0; ringPos = 0; blocks = 0; peakLin = 0.0f; holdL = holdR = 0.0f;
        for (auto& v : ring) v = 0.0;
        for (int b = 0; b < numBins; ++b) { sums[b] = 0.0; counts[b] = 0.0; }
        momentary.store (-100.0f); shortTerm.store (-100.0f); integrated.store (-100.0f); peakDb.store (-100.0f);
    }
};


// Next Level Essential: procesador de master "todo en uno".
// Cadena: Input -> EQ estilo API 560 -> color analogico -> compresor multibanda -> saturacion EN PARALELO -> EQ sencillo (graves/agudos)
//         -> EQ grafico estilo Pro-Q -> ancho -> Compresor multibanda (3 bandas)
//         -> Saturacion -> Ancho estereo -> Loudness -> Limitador (techo)
class NextLevelProcessor : public juce::AudioProcessor
{
public:
    static constexpr int numBands = 28; // bandas de 1/3 de octava, 31 Hz a 16 kHz
    static inline const juce::StringArray genres { "Sin referencia", "Pop", "Hip-Hop / Trap", "EDM", "Rock", "Reggaeton",
                                                   "Jazz / Acustico", "Clasica", "Feid (aprox.)", "Bad Bunny (aprox.)",
                                                   "Daddy Yankee (aprox.)", "Rauw Alejandro (aprox.)", "Blessd (aprox.)", "Capturada" };

    juce::AudioProcessorValueTreeState apvts;

    // --- Datos para el analizador (audio thread -> editor) ---
    juce::AbstractFifo fifo { 1 << 15 };
    std::array<float, 1 << 15> fifoData {};
    std::array<std::atomic<float>, numBands> captured {};
    std::atomic<bool> hasCapture { false };

    // --- Medidor LUFS ---
    LoudnessMeter meter;
    std::atomic<float> autoGainDb { 3.0f };
    float autoDb = 3.0f;

    // --- EQ grafico de 10 bandas (estilo API 560) ---
    static constexpr int numEq = 10;
    static constexpr float eqFreqs[numEq] = { 31.5f, 63.0f, 125.0f, 250.0f, 500.0f, 1000.0f, 2000.0f, 4000.0f, 8000.0f, 16000.0f };
    static constexpr const char* eqIds[numEq]    = { "eq31", "eq63", "eq125", "eq250", "eq500", "eq1k", "eq2k", "eq4k", "eq8k", "eq16k" };
    static constexpr const char* eqLabels[numEq] = { "31", "63", "125", "250", "500", "1k", "2k", "4k", "8k", "16k" };

    // --- EQ grafico estilo Pro-Q (8 bandas: activa, freq, ganancia, Q, tipo) ---
    static constexpr int numPq = 8;
    static juce::String pqId (int band, int kind)
    {
        static const char* k[5] = { "on", "f", "g", "q", "t" };
        return "pq" + juce::String (band + 1) + k[kind];
    }

    // tipo: 0 campana, 1 shelf graves, 2 shelf agudos, 3 corte graves, 4 corte agudos
    static juce::dsp::IIR::Coefficients<float>::Ptr makePqCoeffs (int type, double sr, float f, float gDb, float q)
    {
        using C = juce::dsp::IIR::Coefficients<float>;
        f = juce::jlimit (10.0f, (float) (sr * 0.49), f);
        const float gain = juce::Decibels::decibelsToGain (gDb);
        switch (type)
        {
            case 1:  return C::makeLowShelf (sr, f, q, gain);
            case 2:  return C::makeHighShelf (sr, f, q, gain);
            case 3:  return C::makeHighPass (sr, f, q);
            case 4:  return C::makeLowPass (sr, f, q);
            default: return C::makePeakFilter (sr, f, q, gain);
        }
    }

    void pushToFifo (const float* l, const float* r, int n)
    {
        int s1, z1, s2, z2;
        fifo.prepareToWrite (n, s1, z1, s2, z2);
        for (int i = 0; i < z1; ++i) fifoData[(size_t) (s1 + i)] = 0.5f * (l[i] + r[i]);
        for (int i = 0; i < z2; ++i) fifoData[(size_t) (s2 + i)] = 0.5f * (l[z1 + i] + r[z1 + i]);
        fifo.finishedWrite (z1 + z2);
    }

    int pullSamples (float* dest, int maxN)
    {
        int s1, z1, s2, z2;
        fifo.prepareToRead (maxN, s1, z1, s2, z2);
        for (int i = 0; i < z1; ++i) dest[i] = fifoData[(size_t) (s1 + i)];
        for (int i = 0; i < z2; ++i) dest[z1 + i] = fifoData[(size_t) (s2 + i)];
        fifo.finishedRead (z1 + z2);
        return z1 + z2;
    }

    void setCapturedCurve (const std::array<float, numBands>& c)
    {
        juce::StringArray t;
        for (size_t b = 0; b < (size_t) numBands; ++b)
        {
            captured[b].store (c[b]);
            t.add (juce::String (c[b], 3));
        }
        hasCapture = true;
        apvts.state.setProperty ("refCurve", t.joinIntoString (","), nullptr);
    }

    void loadCapturedFromState()
    {
        juce::StringArray t;
        t.addTokens (apvts.state.getProperty ("refCurve").toString(), ",", "");
        if (t.size() != numBands) return;
        for (int b = 0; b < numBands; ++b) captured[(size_t) b].store (t[b].getFloatValue());
        hasCapture = true;
    }

    NextLevelProcessor()
        : AudioProcessor (BusesProperties()
                              .withInput  ("Input",  juce::AudioChannelSet::stereo(), true)
                              .withOutput ("Output", juce::AudioChannelSet::stereo(), true)),
          apvts (*this, nullptr, "PARAMS", createLayout())
    {
        for (int b = 0; b < numPq; ++b)
            for (int k = 0; k < 5; ++k)
                pqNames[(size_t) b][(size_t) k] = pqId (b, k);

        // Preset de mastering por defecto (si el DAW trae un estado guardado, este lo reemplaza)
        Presets::apply (apvts, Presets::full (0));
    }

    //==============================================================================
    void prepareToPlay (double sr, int blockSize) override
    {
        sampleRate = sr;
        meter.prepare (sr);
        autoDb = 3.0f;
        lastEq.fill (1000.0f);
        for (auto& s : pqLast) s = PqState {};
        pqActive.fill (false);
        for (auto& band : pq) for (auto& f : band) f.reset();
        for (auto& band : eq) for (auto& f : band) f.reset();
        juce::dsp::ProcessSpec spec { sr, (juce::uint32) blockSize, 2 };

        xo1.prepare (spec);  xo1.setCutoffFrequency (200.0f);
        xo2.prepare (spec);  xo2.setCutoffFrequency (3000.0f);
        ap2.prepare (spec);  ap2.setType (juce::dsp::LinkwitzRileyFilterType::allpass);
        ap2.setCutoffFrequency (3000.0f);
        xo1.reset(); xo2.reset(); ap2.reset();

        limiter.prepare (spec);
        limiter.setRelease (80.0f);
        limiter.reset();

        for (auto& f : lowShelf)  f.reset();
        for (auto& f : highShelf) f.reset();
        lastLowDb = lastHighDb = 1000.0f; // fuerza recalcular coeficientes

        bandLow .setTimes (sr, 30.0f, 250.0f);
        bandMid .setTimes (sr, 15.0f, 150.0f);
        bandHigh.setTimes (sr,  5.0f, 100.0f);

        inGain.reset (sr, 0.03); sat.reset (sr, 0.03);
        satMix.reset (sr, 0.03); colorAmt.reset (sr, 0.03);
        width.reset (sr, 0.03);  loud.reset (sr, 0.03);
        inGain.setCurrentAndTargetValue (juce::Decibels::decibelsToGain (get ("input")));
        sat   .setCurrentAndTargetValue (get ("sat"));
        satMix.setCurrentAndTargetValue (get ("satMix"));
        colorAmt.setCurrentAndTargetValue (get ("color"));
        {
            const float lp = (float) juce::jmin (16000.0, sr * 0.45);
            for (auto& f : wetHP) { f.coefficients = juce::dsp::IIR::Coefficients<float>::makeHighPass (sr, 90.0f, 0.707f); f.reset(); }
            for (auto& f : wetLP) { f.coefficients = juce::dsp::IIR::Coefficients<float>::makeLowPass  (sr, lp, 0.707f);   f.reset(); }
            for (auto& f : colorLow) f.reset();
            for (auto& f : colorAir) f.reset();
            lastColor = -1.0f;
            dcX[0] = dcX[1] = dcY[0] = dcY[1] = 0.0f;
        }
        width .setCurrentAndTargetValue (get ("width"));
        loud  .setCurrentAndTargetValue (juce::Decibels::decibelsToGain (get ("loud")));
    }

    void releaseResources() override {}

    bool isBusesLayoutSupported (const BusesLayout& l) const override
    {
        return l.getMainOutputChannelSet() == juce::AudioChannelSet::stereo()
            && l.getMainInputChannelSet()  == juce::AudioChannelSet::stereo();
    }

    //==============================================================================
    void processBlock (juce::AudioBuffer<float>& buffer, juce::MidiBuffer&) override
    {
        juce::ScopedNoDenormals noDenormals;
        if (buffer.getNumChannels() < 2) return;

        const int n = buffer.getNumSamples();

        updateEq();
        updatePq();
        updateShelves();
        updateColor();

        inGain.setTargetValue (juce::Decibels::decibelsToGain (get ("input")));
        sat   .setTargetValue (get ("sat"));
        satMix.setTargetValue (get ("satMix"));
        colorAmt.setTargetValue (get ("color"));
        width .setTargetValue (get ("width"));
        // Loudness automatico: lleva la sonoridad (corto plazo) al objetivo LUFS, despacio para no bombear
        const bool autoOn = get ("auto") > 0.5f;
        if (autoOn)
        {
            const float st = meter.shortTerm.load();
            if (st > -60.0f)
            {
                const float e = juce::jlimit (-3.0f, 3.0f, get ("target") - st);
                autoDb = juce::jlimit (0.0f, 18.0f, autoDb + e * 0.15f * (float) n / (float) sampleRate);
            }
            autoGainDb.store (autoDb);
        }
        loud  .setTargetValue (juce::Decibels::decibelsToGain (autoOn ? autoDb : get ("loud")));

        const bool eqOn = get ("eqOn") > 0.5f;
        const float comp    = get ("comp");
        const float ratio   = 1.0f + comp * 2.5f;
        const float thresh  = -10.0f - comp * 10.0f;
        const float makeup  = juce::Decibels::decibelsToGain (comp * 3.0f);
        const float ceilDb  = get ("ceiling");
        const float ceilLin = juce::Decibels::decibelsToGain (ceilDb);

        auto gainFor = [&] (Band& b, float level)
        {
            b.env = level > b.env ? b.atk * b.env + (1.0f - b.atk) * level
                                  : b.rel * b.env + (1.0f - b.rel) * level;
            const float over = juce::Decibels::gainToDecibels (b.env, -100.0f) - thresh;
            if (over <= 0.0f) return makeup;
            return makeup * juce::Decibels::decibelsToGain (-over * (1.0f - 1.0f / ratio));
        };

        float* L = buffer.getWritePointer (0);
        float* R = buffer.getWritePointer (1);

        for (int i = 0; i < n; ++i)
        {
            const float gIn = inGain.getNextValue();
            float l = L[i] * gIn;
            float r = R[i] * gIn;

            // EQ grafico estilo API 560 (antes del proceso de master)
            if (eqOn)
                for (size_t b = 0; b < (size_t) numEq; ++b)
                {
                    l = eq[b][0].processSample (l);
                    r = eq[b][1].processSample (r);
                }

            // Color analogico: saturacion suave tipo transformador/cinta (armonicos leves, sin cambiar el nivel)
            const float cs = colorAmt.getNextValue();
            if (cs > 0.0001f)
            {
                const float k = 1.0f + 0.4f * cs, bi = 0.08f * cs, tbi = std::tanh (bi);
                auto colorSat = [&] (float x, int ch)
                {
                    const float y = (std::tanh (x * k + bi) - tbi) / k;
                    const float o = y - dcX[ch] + 0.9995f * dcY[ch]; // bloqueo de continua
                    dcX[ch] = y; dcY[ch] = o;
                    return o;
                };
                l = colorSat (l, 0);
                r = colorSat (r, 1);
            }

            // Division en 3 bandas (Linkwitz-Riley, con all-pass para alinear fase)
            float lLo, lHi, rLo, rHi, lMid, lHigh, rMid, rHigh;
            xo1.processSample (0, l, lLo, lHi);
            xo1.processSample (1, r, rLo, rHi);
            xo2.processSample (0, lHi, lMid, lHigh);
            xo2.processSample (1, rHi, rMid, rHigh);
            lLo = ap2.processSample (0, lLo);
            rLo = ap2.processSample (1, rLo);

            // Compresion enlazada por banda (misma reduccion en L y R)
            const float gLo   = gainFor (bandLow,  juce::jmax (std::abs (lLo),   std::abs (rLo)));
            const float gMid  = gainFor (bandMid,  juce::jmax (std::abs (lMid),  std::abs (rMid)));
            const float gHigh = gainFor (bandHigh, juce::jmax (std::abs (lHigh), std::abs (rHigh)));

            l = lLo * gLo + lMid * gMid + lHigh * gHigh;
            r = rLo * gLo + rMid * gMid + rHigh * gHigh;

            // Saturacion EN PARALELO: el camino seco queda intacto y el saturado (sin graves, sin aspereza) se mezcla debajo
            const float drive = sat.getNextValue();
            const float mixP  = satMix.getNextValue();
            if (mixP > 0.0001f)
            {
                const float pre  = 1.0f + drive * 7.0f;
                const float bias = 0.10f * drive;           // asimetria: armonicos pares (calidez)
                const float tb   = std::tanh (bias);
                const float wl = wetLP[0].processSample (wetHP[0].processSample ((std::tanh (l * pre + bias) - tb) / pre));
                const float wr = wetLP[1].processSample (wetHP[1].processSample ((std::tanh (r * pre + bias) - tb) / pre));
                l = l * (1.0f - 0.3f * mixP) + wl * mixP * 0.9f;
                r = r * (1.0f - 0.3f * mixP) + wr * mixP * 0.9f;
            }

            // Tono analogico: calidez en graves y aire en agudos (segun "Color")
            l = colorAir[0].processSample (colorLow[0].processSample (l));
            r = colorAir[1].processSample (colorLow[1].processSample (r));

            // EQ sencillo de graves/agudos (despues del compresor y la saturacion)
            l = highShelf[0].processSample (lowShelf[0].processSample (l));
            r = highShelf[1].processSample (lowShelf[1].processSample (r));

            // EQ grafico estilo Pro-Q
            for (size_t b = 0; b < (size_t) numPq; ++b)
                if (pqActive[b])
                {
                    l = pq[b][0].processSample (l);
                    r = pq[b][1].processSample (r);
                }

            // Ancho estereo (Mid/Side)
            const float w = width.getNextValue();
            const float m = 0.5f * (l + r);
            const float sd = 0.5f * (l - r) * w;
            l = m + sd;
            r = m - sd;

            // Loudness (empuja hacia el limitador)
            const float gLoud = loud.getNextValue();
            L[i] = l * gLoud;
            R[i] = r * gLoud;
        }

        // Limitador
        limiter.setThreshold (ceilDb);
        juce::dsp::AudioBlock<float> block (buffer);
        limiter.process (juce::dsp::ProcessContextReplacing<float> (block));

        // Seguro final: nunca pasar del techo
        for (int ch = 0; ch < 2; ++ch)
        {
            float* d = buffer.getWritePointer (ch);
            for (int i = 0; i < n; ++i)
                d[i] = juce::jlimit (-ceilLin, ceilLin, d[i]);
        }

        // Copia de la salida final para el analizador
        pushToFifo (buffer.getReadPointer (0), buffer.getReadPointer (1), n);
        meter.process (buffer.getReadPointer (0), buffer.getReadPointer (1), n);
    }

    //==============================================================================
    juce::AudioProcessorEditor* createEditor() override; // definido en PluginEditor.cpp
    bool hasEditor() const override { return true; }

    const juce::String getName() const override { return "Next Level Essential"; }
    bool acceptsMidi() const override { return false; }
    bool producesMidi() const override { return false; }
    double getTailLengthSeconds() const override { return 0.0; }

    int getNumPrograms() override { return 1; }
    int getCurrentProgram() override { return 0; }
    void setCurrentProgram (int) override {}
    const juce::String getProgramName (int) override { return {}; }
    void changeProgramName (int, const juce::String&) override {}

    void getStateInformation (juce::MemoryBlock& dest) override
    {
        if (auto xml = apvts.copyState().createXml())
            copyXmlToBinary (*xml, dest);
    }

    void setStateInformation (const void* data, int size) override
    {
        if (auto xml = getXmlFromBinary (data, size))
            if (xml->hasTagName (apvts.state.getType()))
            {
                apvts.replaceState (juce::ValueTree::fromXml (*xml));
                loadCapturedFromState();
            }
    }

private:
    struct Band
    {
        float env = 0.0f, atk = 0.0f, rel = 0.0f;
        void setTimes (double sr, float attackMs, float releaseMs)
        {
            atk = (float) std::exp (-1.0 / (sr * attackMs  * 0.001));
            rel = (float) std::exp (-1.0 / (sr * releaseMs * 0.001));
            env = 0.0f;
        }
    };

    float get (juce::StringRef id) const { return apvts.getRawParameterValue (id)->load(); }

    void updatePq()
    {
        for (size_t b = 0; b < (size_t) numPq; ++b)
        {
            const auto& n = pqNames[b];
            const bool  on = get (n[0]) > 0.5f;
            const float f = get (n[1]), g = get (n[2]), q = get (n[3]);
            const int   t = (int) get (n[4]);
            auto& s = pqLast[b];
            if (on == s.on && f == s.f && g == s.g && q == s.q && t == s.t) continue;
            if (on && ! s.on) for (auto& flt : pq[b]) flt.reset();
            s = PqState { on, f, g, q, t };
            pqActive[b] = on;
            if (on)
            {
                auto c = makePqCoeffs (t, sampleRate, f, g, q);
                for (auto& flt : pq[b]) flt.coefficients = c;
            }
        }
    }

    void updateEq()
    {
        for (int b = 0; b < numEq; ++b)
        {
            const float g = get (eqIds[b]);
            if (g == lastEq[(size_t) b]) continue;
            lastEq[(size_t) b] = g;
            const float q = 0.7f + std::abs (g) / 12.0f * 1.5f; // Q proporcional a la ganancia
            auto c = juce::dsp::IIR::Coefficients<float>::makePeakFilter (sampleRate, eqFreqs[b], q, juce::Decibels::decibelsToGain (g));
            for (auto& f : eq[(size_t) b]) f.coefficients = c;
        }
    }

    void updateShelves()
    {
        const float lo = get ("low"), hi = get ("high");
        if (lo != lastLowDb)
        {
            auto c = juce::dsp::IIR::Coefficients<float>::makeLowShelf (
                sampleRate, 120.0f, 0.707f, juce::Decibels::decibelsToGain (lo));
            for (auto& f : lowShelf) f.coefficients = c;
            lastLowDb = lo;
        }
        if (hi != lastHighDb)
        {
            auto c = juce::dsp::IIR::Coefficients<float>::makeHighShelf (
                sampleRate, 9000.0f, 0.707f, juce::Decibels::decibelsToGain (hi));
            for (auto& f : highShelf) f.coefficients = c;
            lastHighDb = hi;
        }
    }

    void updateColor()
    {
        const float c = get ("color");
        if (c == lastColor) return;
        lastColor = c;
        auto lo  = juce::dsp::IIR::Coefficients<float>::makeLowShelf  (sampleRate, 90.0f, 0.7f, juce::Decibels::decibelsToGain (1.8f * c));
        auto air = juce::dsp::IIR::Coefficients<float>::makeHighShelf (sampleRate, (float) juce::jmin (11000.0, sampleRate * 0.45),
                                                                       0.6f, juce::Decibels::decibelsToGain (2.2f * c));
        for (auto& f : colorLow) f.coefficients = lo;
        for (auto& f : colorAir) f.coefficients = air;
    }

    static juce::AudioProcessorValueTreeState::ParameterLayout createLayout()
    {
        using namespace juce;
        AudioProcessorValueTreeState::ParameterLayout p;
        auto add = [&] (const char* id, const char* name, float lo, float hi, float def)
        {
            p.add (std::make_unique<AudioParameterFloat> (ParameterID { id, 1 }, name,
                                                          NormalisableRange<float> (lo, hi, 0.01f), def));
        };
        add ("input",   "Input (dB)",         -12.0f, 12.0f, 0.0f);
        add ("low",     "Graves (dB)",         -6.0f,  6.0f, 0.0f);
        add ("high",    "Agudos (dB)",         -6.0f,  6.0f, 0.0f);
        add ("comp",    "Compresion",           0.0f,  1.0f, 0.3f);
        add ("sat",     "Drive saturacion",     0.0f,  1.0f, 0.30f);
        add ("satMix",  "Saturacion paralela",  0.0f,  1.0f, 0.35f);
        add ("color",   "Color analogico",      0.0f,  1.0f, 0.60f);
        add ("width",   "Ancho estereo",        0.0f,  2.0f, 1.0f);
        add ("loud",    "Loudness (dB)",        0.0f, 12.0f, 3.0f);
        add ("ceiling", "Techo (dB)",          -3.0f,  0.0f, -0.3f);
        p.add (std::make_unique<AudioParameterChoice> (ParameterID { "genre", 1 }, "Referencia", genres, 1));
        for (int b = 0; b < numEq; ++b)
            p.add (std::make_unique<AudioParameterFloat> (ParameterID { eqIds[b], 1 }, String ("EQ ") + eqLabels[b],
                                                          NormalisableRange<float> (-12.0f, 12.0f, 0.1f), 0.0f));
        p.add (std::make_unique<AudioParameterBool> (ParameterID { "eqOn", 1 }, "EQ activo", true));
        p.add (std::make_unique<AudioParameterBool> (ParameterID { "auto", 1 }, "Loudness automatico", true));
        add ("target", "Objetivo (LUFS)", -14.0f, -5.0f, -9.0f);

        static const float defF[numPq] = { 60.0f, 150.0f, 400.0f, 1000.0f, 2500.0f, 5000.0f, 10000.0f, 16000.0f };
        for (int b = 0; b < numPq; ++b)
        {
            NormalisableRange<float> fr (20.0f, 20000.0f);  fr.setSkewForCentre (1000.0f);
            NormalisableRange<float> qr (0.1f, 18.0f);      qr.setSkewForCentre (1.0f);
            const String n = "EQ" + String (b + 1);
            p.add (std::make_unique<AudioParameterBool>   (ParameterID { pqId (b, 0), 1 }, n + " activa", false));
            p.add (std::make_unique<AudioParameterFloat>  (ParameterID { pqId (b, 1), 1 }, n + " freq", fr, defF[b]));
            p.add (std::make_unique<AudioParameterFloat>  (ParameterID { pqId (b, 2), 1 }, n + " ganancia",
                                                           NormalisableRange<float> (-18.0f, 18.0f, 0.1f), 0.0f));
            p.add (std::make_unique<AudioParameterFloat>  (ParameterID { pqId (b, 3), 1 }, n + " Q", qr, 1.0f));
            p.add (std::make_unique<AudioParameterChoice> (ParameterID { pqId (b, 4), 1 }, n + " tipo",
                                                           StringArray { "Campana", "Shelf graves", "Shelf agudos", "Corte graves", "Corte agudos" }, 0));
        }
        return p;
    }

    double sampleRate = 44100.0;
    juce::dsp::LinkwitzRileyFilter<float> xo1, xo2, ap2;
    juce::dsp::Limiter<float> limiter;
    std::array<juce::dsp::IIR::Filter<float>, 2> lowShelf, highShelf;
    float lastLowDb = 1000.0f, lastHighDb = 1000.0f;
    std::array<juce::dsp::IIR::Filter<float>, 2> colorLow, colorAir, wetHP, wetLP;
    float lastColor = -1.0f;
    float dcX[2] = { 0.0f, 0.0f }, dcY[2] = { 0.0f, 0.0f };
    Band bandLow, bandMid, bandHigh;
    std::array<std::array<juce::dsp::IIR::Filter<float>, 2>, numEq> eq;
    std::array<float, numEq> lastEq {};

    struct PqState { bool on = false; float f = 0.0f, g = 0.0f, q = 0.0f; int t = -1; };
    std::array<PqState, numPq> pqLast {};
    std::array<bool, numPq> pqActive {};
    std::array<std::array<juce::dsp::IIR::Filter<float>, 2>, numPq> pq;
    std::array<std::array<juce::String, 5>, numPq> pqNames;
    juce::SmoothedValue<float> inGain, sat, satMix, colorAmt, width, loud;

    JUCE_DECLARE_NON_COPYABLE_WITH_LEAK_DETECTOR (NextLevelProcessor)
};
