#pragma once

#include <juce_audio_processors/juce_audio_processors.h>
#include <vector>

// Presets de fabrica. Son puntos de partida aproximados, no ajustes "magicos":
// escucha y ajusta segun tu cancion.
namespace Presets
{
    struct PV { juce::String id; float v; };
    using Values = std::vector<PV>;

    inline void apply (juce::AudioProcessorValueTreeState& apvts, const Values& vals)
    {
        for (auto& pv : vals)
            if (auto* p = apvts.getParameter (pv.id))
                p->setValueNotifyingHost (p->convertTo0to1 (pv.v));
    }

    inline void append (Values& a, const Values& b) { a.insert (a.end(), b.begin(), b.end()); }

    //==========================================================================
    // 1 - EQ estilo API 560 (31, 63, 125, 250, 500, 1k, 2k, 4k, 8k, 16k)
    inline const juce::StringArray apiNames { "Plano", "Master suave", "Calido", "Brillante",
                                              "Graves potentes", "Limpiar lodo", "Presencia vocal",
                                              "Pop moderno", "Sub 808", "Cinta calida", "Abrir medios", "Urbano latino" };
    inline Values api (int i)
    {
        static const float t[12][10] = {
            {  0.0f,  0.0f,  0.0f,  0.0f,  0.0f,  0.0f,  0.0f,  0.0f,  0.0f,  0.0f },
            {  0.0f,  1.0f,  0.5f, -1.0f,  0.0f,  0.0f,  0.5f,  1.0f,  1.5f,  2.0f },
            {  1.0f,  1.5f,  1.0f,  0.5f,  0.0f, -0.5f, -0.5f, -1.0f, -1.5f, -2.0f },
            { -1.0f,  0.0f,  0.0f, -0.5f,  0.0f,  0.5f,  1.0f,  2.0f,  2.5f,  3.0f },
            {  2.0f,  3.0f,  2.0f,  0.0f, -1.0f,  0.0f,  0.0f,  0.0f,  0.5f,  1.0f },
            {  0.0f,  0.0f, -1.0f, -2.5f, -1.0f,  0.0f,  0.0f,  0.5f,  1.0f,  1.0f },
            { -1.0f, -0.5f,  0.0f, -1.0f,  0.0f,  1.0f,  2.5f,  1.5f,  1.0f,  1.0f },
            {  0.5f,  1.0f,  0.0f, -1.0f, -0.5f,  0.0f,  1.0f,  1.5f,  2.0f,  2.5f },
            {  3.0f,  3.0f,  1.0f, -1.5f, -1.0f,  0.0f,  0.0f,  0.5f,  1.0f,  1.0f },
            {  1.5f,  1.5f,  1.0f,  0.5f,  0.0f, -0.5f, -0.5f, -0.5f, -1.0f, -1.0f },
            {  0.0f,  0.0f, -0.5f, -1.0f,  0.5f,  1.5f,  1.5f,  1.0f,  0.5f,  0.5f },
            {  1.5f,  2.5f,  1.5f, -1.0f, -1.5f,  0.0f,  1.0f,  1.5f,  2.0f,  2.0f } };
        static const char* ids[10] = { "eq31", "eq63", "eq125", "eq250", "eq500", "eq1k", "eq2k", "eq4k", "eq8k", "eq16k" };
        Values v;
        for (int k = 0; k < 10; ++k) v.push_back ({ ids[k], t[i][k] });
        v.push_back ({ "eqOn", 1.0f });
        return v;
    }

    //==========================================================================
    // 2 - Compresor, saturacion en paralelo, color y EQ sencillo (Compresion, Drive, Paralelo, Color, Graves, Agudos)
    inline const juce::StringArray dynNames { "Limpio (neutro)", "Suave", "Master estandar", "Glue (pegado)",
                                              "Fuerte", "Calido analogico", "Paralelo suave", "Paralelo potente",
                                              "Cinta (tape)", "Brillo y aire", "Cuerpo y pegada", "Transparente" };
    inline Values dyn (int i)
    {
        static const float t[12][6] = {
            { 0.00f, 0.00f, 0.00f, 0.00f,  0.0f,  0.0f },
            { 0.25f, 0.25f, 0.20f, 0.40f,  0.0f,  0.0f },
            { 0.35f, 0.30f, 0.35f, 0.60f,  0.5f,  1.0f },
            { 0.55f, 0.30f, 0.35f, 0.55f,  0.5f,  0.5f },
            { 0.70f, 0.45f, 0.50f, 0.65f,  1.0f,  1.5f },
            { 0.40f, 0.40f, 0.45f, 0.85f,  1.5f, -0.5f },
            { 0.30f, 0.35f, 0.30f, 0.55f,  0.5f,  1.0f },
            { 0.45f, 0.60f, 0.60f, 0.65f,  1.0f,  1.5f },
            { 0.35f, 0.45f, 0.40f, 0.90f,  1.0f, -0.5f },
            { 0.35f, 0.35f, 0.35f, 0.70f,  0.0f,  2.5f },
            { 0.50f, 0.50f, 0.50f, 0.75f,  2.0f,  0.5f },
            { 0.25f, 0.15f, 0.15f, 0.30f,  0.0f,  0.5f } };
        return { { "comp", t[i][0] }, { "sat", t[i][1] }, { "satMix", t[i][2] }, { "color", t[i][3] },
                 { "low", t[i][4] }, { "high", t[i][5] } };
    }

    //==========================================================================
    // 3 - EQ grafico estilo Pro-Q. Tipos: 0 campana, 1 shelf graves, 2 shelf agudos, 3 corte graves, 4 corte agudos
    inline const juce::StringArray proNames { "Vacio (sin bandas)", "Limpieza basica", "Aire y claridad",
                                              "Master completo", "Cuerpo (graves)", "Hip-Hop / Trap", "Reggaeton",
                                              "Pop brillante", "Domar aspereza", "Corte sub y aire" };
    inline Values pro (int i)
    {
        struct B { float f, g, q; int t; };
        static const std::vector<std::vector<B>> tables = {
            {},
            { { 30.0f, 0.0f, 0.71f, 3 }, { 250.0f, -1.5f, 1.0f, 0 }, { 10000.0f, 1.0f, 0.7f, 2 } },
            { { 25.0f, 0.0f, 0.71f, 3 }, { 3000.0f, 1.0f, 0.8f, 0 }, { 12000.0f, 2.0f, 0.7f, 2 } },
            { { 28.0f, 0.0f, 0.71f, 3 }, { 200.0f, -1.2f, 1.0f, 0 }, { 3500.0f, 0.8f, 1.2f, 0 }, { 11000.0f, 1.5f, 0.7f, 2 } },
            { { 25.0f, 0.0f, 0.71f, 3 }, { 100.0f, 1.5f, 0.7f, 1 }, { 350.0f, -1.0f, 1.2f, 0 } },
            { { 28.0f, 0.0f, 0.71f, 3 }, { 60.0f, 1.5f, 0.9f, 0 }, { 300.0f, -1.5f, 1.0f, 0 }, { 4500.0f, 1.0f, 1.0f, 0 }, { 12000.0f, 2.0f, 0.7f, 2 } },
            { { 25.0f, 0.0f, 0.71f, 3 }, { 80.0f, 1.2f, 0.8f, 0 }, { 250.0f, -1.2f, 1.1f, 0 }, { 2800.0f, 0.8f, 1.0f, 0 }, { 11000.0f, 1.8f, 0.7f, 2 } },
            { { 30.0f, 0.0f, 0.71f, 3 }, { 200.0f, -1.0f, 1.0f, 0 }, { 5000.0f, 1.2f, 1.0f, 0 }, { 12000.0f, 2.5f, 0.7f, 2 } },
            { { 28.0f, 0.0f, 0.71f, 3 }, { 3200.0f, -1.5f, 2.0f, 0 }, { 7000.0f, -1.0f, 2.0f, 0 }, { 13000.0f, 1.0f, 0.7f, 2 } },
            { { 32.0f, 0.0f, 0.80f, 3 }, { 16000.0f, 2.0f, 0.7f, 2 } } };

        Values v;
        const auto& bands = tables[(size_t) i];
        for (int b = 0; b < 8; ++b)
        {
            const juce::String n = "pq" + juce::String (b + 1);
            if (b < (int) bands.size())
            {
                const auto& x = bands[(size_t) b];
                v.push_back ({ n + "on", 1.0f });
                v.push_back ({ n + "f", x.f });
                v.push_back ({ n + "g", x.g });
                v.push_back ({ n + "q", x.q });
                v.push_back ({ n + "t", (float) x.t });
            }
            else
                v.push_back ({ n + "on", 0.0f });
        }
        return v;
    }

    //==========================================================================
    // Presets completos (toda la cadena). El indice 0 es el preset por defecto al abrir el plugin.
    // Los "Estilo ..." son aproximaciones por estilo (no estan medidos de las canciones reales).
    // Indices de la curva de referencia (parametro "genre"): 0 sin referencia, 1 Pop, 2 Hip-Hop, 3 EDM, 4 Rock,
    // 5 Reggaeton, 6 Jazz, 7 Clasica, 8 Feid, 9 Bad Bunny, 10 Daddy Yankee, 11 Rauw Alejandro, 12 Blessd, 13 Capturada.
    inline const juce::StringArray fullNames { "Master por defecto", "Estilo Feid (aprox.)", "Estilo Bad Bunny (aprox.)",
                                               "Estilo Daddy Yankee (aprox.)", "Estilo Rauw Alejandro (aprox.)",
                                               "Estilo Blessd (aprox.)", "Pop radio", "Hip-Hop / Trap", "EDM / Club",
                                               "Rock", "Reggaeton", "Jazz / Acustico", "Suave (streaming)",
                                               "Plano (todo apagado)",
                                               "Perreo / Club latino", "Latin Pop", "Trap latino oscuro", "R&B suave",
                                               "Urbano melodico", "Dembow", "Acustico calido", "Master maximo (fuerte)" };
    inline Values full (int i)
    {
        struct F { int api, dyn, pro; float input, width, loud, ceiling; int genre; float target; int autoOn; };
        static const F t[22] = {
            // api dyn pro  input width  loud  techo  genre objetivo auto
            { 1, 2, 3, 0.0f, 1.00f, 3.0f, -0.3f,  1,  -9.0f, 1 }, // Master por defecto
            { 3, 3, 2, 0.0f, 1.10f, 3.0f, -0.3f,  8,  -9.0f, 1 }, // Feid
            { 4, 3, 4, 0.0f, 1.00f, 3.0f, -0.3f,  9,  -8.0f, 1 }, // Bad Bunny
            { 4, 4, 1, 0.0f, 1.00f, 3.0f, -0.3f, 10,  -7.5f, 1 }, // Daddy Yankee
            { 3, 2, 3, 0.0f, 1.25f, 3.0f, -0.3f, 11,  -9.0f, 1 }, // Rauw Alejandro
            { 1, 3, 2, 0.0f, 1.10f, 3.0f, -0.3f, 12,  -8.5f, 1 }, // Blessd
            { 1, 2, 2, 0.0f, 1.10f, 4.0f, -0.3f,  1,  -9.0f, 1 }, // Pop radio
            { 4, 3, 4, 0.0f, 1.00f, 4.5f, -0.3f,  2,  -8.0f, 1 }, // Hip-Hop / Trap
            { 4, 4, 2, 0.0f, 1.20f, 6.0f, -0.3f,  3,  -7.0f, 1 }, // EDM / Club
            { 2, 3, 1, 0.0f, 1.00f, 4.0f, -0.3f,  4,  -9.0f, 1 }, // Rock
            { 4, 3, 4, 0.0f, 1.00f, 5.0f, -0.3f,  5,  -8.0f, 1 }, // Reggaeton
            { 2, 1, 1, 0.0f, 1.00f, 1.0f, -0.5f,  6, -13.0f, 1 }, // Jazz / Acustico
            { 1, 1, 3, 0.0f, 1.00f, 1.5f, -1.0f,  1, -14.0f, 1 }, // Suave (streaming)
            { 0, 0, 0, 0.0f, 1.00f, 0.0f, -0.3f,  0,  -9.0f, 0 }, // Plano
            {11, 7, 6, 0.0f, 1.10f, 5.5f, -0.3f,  5,  -7.5f, 1 }, // Perreo / Club latino
            { 7, 6, 7, 0.0f, 1.15f, 4.0f, -0.3f,  1,  -9.0f, 1 }, // Latin Pop
            { 8, 5, 5, 0.0f, 1.00f, 4.5f, -0.3f,  2,  -8.0f, 1 }, // Trap latino oscuro
            { 9, 8, 3, 0.0f, 1.10f, 2.5f, -0.5f,  1, -11.0f, 1 }, // R&B suave
            { 3, 9, 2, 0.0f, 1.20f, 4.0f, -0.3f,  5,  -9.0f, 1 }, // Urbano melodico
            { 4,10, 6, 0.0f, 1.00f, 5.5f, -0.3f,  5,  -7.5f, 1 }, // Dembow
            { 2, 5, 1, 0.0f, 1.00f, 1.5f, -0.5f,  6, -13.0f, 1 }, // Acustico calido
            { 4, 7, 3, 0.0f, 1.10f, 7.0f, -0.3f,  3,  -6.5f, 1 } }; // Master maximo

        const auto& f = t[i];
        Values v = api (f.api);
        append (v, dyn (f.dyn));
        append (v, pro (f.pro));
        v.push_back ({ "input",   f.input });
        v.push_back ({ "width",   f.width });
        v.push_back ({ "loud",    f.loud });
        v.push_back ({ "ceiling", f.ceiling });
        v.push_back ({ "genre",   (float) f.genre });
        v.push_back ({ "auto",    (float) f.autoOn });
        v.push_back ({ "target",  f.target });
        return v;
    }
}
