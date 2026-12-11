cmake_minimum_required(VERSION 3.22)
project(NextLevelEssential VERSION 0.1.0)

include(FetchContent)
FetchContent_Declare(JUCE
    GIT_REPOSITORY https://github.com/juce-framework/JUCE.git
    GIT_TAG 8.0.4
    GIT_SHALLOW TRUE)
FetchContent_MakeAvailable(JUCE)

juce_add_plugin(NextLevelEssential
    COMPANY_NAME "MiEmpresa"
    PLUGIN_MANUFACTURER_CODE Miem
    PLUGIN_CODE Nlev
    FORMATS VST3
    PRODUCT_NAME "Next Level Essential"
    IS_SYNTH FALSE
    NEEDS_MIDI_INPUT FALSE
    NEEDS_MIDI_OUTPUT FALSE
    COPY_PLUGIN_AFTER_BUILD FALSE)

juce_add_binary_data(NLEAssets SOURCES
    Assets/logo_full.png
    Assets/logo_mark.png)

target_sources(NextLevelEssential PRIVATE
    Source/PluginProcessor.cpp
    Source/PluginProcessor.h
    Source/PluginEditor.cpp
    Source/PluginEditor.h
    Source/Presets.h)

target_compile_definitions(NextLevelEssential PUBLIC
    JUCE_WEB_BROWSER=0
    JUCE_USE_CURL=0
    JUCE_VST3_CAN_REPLACE_VST2=0)

target_link_libraries(NextLevelEssential
    PRIVATE NLEAssets
            juce::juce_audio_utils
            juce::juce_dsp
    PUBLIC juce::juce_recommended_config_flags
           juce::juce_recommended_warning_flags)
