# Autotune temps réel : compilation de src/duplex.cpp avec RtAudio 6.0.1 (sources dans third_party/)
#
#   make                 compile build/duplex et build/audioprobe
#   make API=pulse       (Linux) PulseAudio au lieu d'ALSA ; API=jack pour JACK
#   make clean

CXX      ?= g++
CXXFLAGS ?= -O2 -std=c++11
RTAUDIO  := third_party/rtaudio
BUILD    := build

UNAME_S := $(shell uname -s)
ifeq ($(UNAME_S),Darwin)
  API_FLAGS := -D__MACOSX_CORE__
  LDLIBS    := -framework CoreAudio -framework CoreFoundation -lpthread
else
  API ?= alsa
  ifeq ($(API),pulse)
    API_FLAGS := -D__LINUX_PULSE__
    LDLIBS    := -lpulse-simple -lpulse -lpthread
  else ifeq ($(API),jack)
    API_FLAGS := -D__UNIX_JACK__
    LDLIBS    := -ljack -lpthread
  else
    API_FLAGS := -D__LINUX_ALSA__
    LDLIBS    := -lasound -lpthread
  endif
endif

CPPFLAGS += -I$(RTAUDIO) $(API_FLAGS)

.PHONY: all clean
all: $(BUILD)/duplex $(BUILD)/audioprobe

$(BUILD):
	mkdir -p $@

$(BUILD)/RtAudio.o: $(RTAUDIO)/RtAudio.cpp $(RTAUDIO)/RtAudio.h | $(BUILD)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) -c $< -o $@

$(BUILD)/duplex: src/duplex.cpp $(BUILD)/RtAudio.o
	$(CXX) $(CXXFLAGS) -Wall $(CPPFLAGS) $^ -o $@ $(LDLIBS)

$(BUILD)/audioprobe: $(RTAUDIO)/tests/audioprobe.cpp $(BUILD)/RtAudio.o
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $^ -o $@ $(LDLIBS)

clean:
	rm -rf $(BUILD)
