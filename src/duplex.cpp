#include "RtAudio.h"
#include <iostream>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
#include <algorithm>

// Q3d : tout le traitement est fait en double (64 bits)
typedef double MY_TYPE;
#define FORMAT RTAUDIO_FLOAT64
#define PI 3.14159265358979

// Q18 : 1 = synthèse additive avec phase continue, 0 = sans phase (comparaison du rapport)
#define USE_PHASE 1
// Q21 : 1 = fenêtre de Hanning + overlap-add, 0 = synthèse directe sur N échantillons
#define USE_OLA 1

// Seuil d'énergie RMS en dessous duquel le buffer est considéré comme silencieux (pas de f0)
#define SILENCE_THRESHOLD 0.015
// Q13 : plage de recherche de f0 (voix)
#define MIN_FREQ 80.0
#define MAX_FREQ 450.0

MY_TYPE *_sintbl = 0;
int maxfftsize = 0;

char *getmem(int leng, unsigned size) {
  char *p = NULL;
  if ((p = (char *)calloc(leng, size)) == NULL){
    fprintf(stderr, "Memory allocation error !\n");
    exit(3);
  }
  return (p);
}

MY_TYPE *dgetmem(int leng) {
  return ((MY_TYPE *)getmem(leng, sizeof(MY_TYPE)));
}

int get_nextpow2(int n) {
  int k = 1;
  while (k < n) k *= 2;
  return k;
}

static int checkm(const int m) {
  int k;
  for (k = 4; k <= m; k <<= 1) {
    if (k == m) return (0);
  }
  return (-1);
}

int fft(MY_TYPE *x, MY_TYPE *y, const int m) {
  int j, lmx, li;
  MY_TYPE *xp, *yp;
  MY_TYPE *sinp, *cosp;
  int lf, lix, tblsize;
  int mv2, mm1;
  MY_TYPE t1, t2;
  MY_TYPE arg;
  if (checkm(m)) return (-1);
  if ((_sintbl == 0) || (maxfftsize < m)) {
    tblsize = m - m / 4 + 1;
    arg = PI / m * 2;
    if (_sintbl != 0) free(_sintbl);
    _sintbl = sinp = dgetmem(tblsize);
    *sinp++ = 0;
    for (j = 1; j < tblsize; j++) *sinp++ = sin(arg * (MY_TYPE) j);
    _sintbl[m / 2] = 0;
    maxfftsize = m;
  }
  lf = maxfftsize / m;
  lmx = m;
  for (;;) {
    lix = lmx;
    lmx /= 2;
    if (lmx <= 1) break;
    sinp = _sintbl;
    cosp = _sintbl + maxfftsize / 4;
    for (j = 0; j < lmx; j++) {
      xp = &x[j];
      yp = &y[j];
      for (li = lix; li <= m; li += lix) {
        t1 = *(xp) - *(xp + lmx);
        t2 = *(yp) - *(yp + lmx);
        *(xp) += *(xp + lmx);
        *(yp) += *(yp + lmx);
        *(xp + lmx) = *cosp * t1 + *sinp * t2;
        *(yp + lmx) = *cosp * t2 - *sinp * t1;
        xp += lix;
        yp += lix;
      }
      sinp += lf;
      cosp += lf;
    }
    lf += lf;
  }
  xp = x;
  yp = y;
  for (li = m / 2; li--; xp += 2, yp += 2) {
    t1 = *(xp) - *(xp + 1);
    t2 = *(yp) - *(yp + 1);
    *(xp) += *(xp + 1);
    *(yp) += *(yp + 1);
    *(xp + 1) = t1;
    *(yp + 1) = t2;
  }
  j = 0;
  xp = x;
  yp = y;
  mv2 = m / 2;
  mm1 = m - 1;
  for (lmx = 0; lmx < mm1; lmx++) {
    if ((li = lmx - j) < 0) {
      t1 = *(xp);
      t2 = *(yp);
      *(xp) = *(xp + li);
      *(yp) = *(yp + li);
      *(xp + li) = t1;
      *(yp + li) = t2;
    }
    li = mv2;
    while (li <= j) {
      j -= li;
      li /= 2;
    }
    j += li;
    xp = x + j;
    yp = y + j;
  }
  return (0);
}

int fftr(MY_TYPE *x, MY_TYPE *y, const int m) {
  int i, j;
  MY_TYPE *xp, *yp, *xq;
  MY_TYPE *yq;
  int mv2, n, tblsize;
  MY_TYPE xt, yt, *sinp, *cosp;
  MY_TYPE arg;
  mv2 = m / 2;
  xq = xp = x;
  yp = y;
  for (i = mv2; --i >= 0;) {
    *xp++ = *xq++;
    *yp++ = *xq++;
  }
  if (fft(x, y, mv2) == -1) return (-1);
  if ((_sintbl == 0) || (maxfftsize < m)) {
    tblsize = m - m / 4 + 1;
    arg = PI / m * 2;
    if (_sintbl != 0) free(_sintbl);
    _sintbl = sinp = dgetmem(tblsize);
    *sinp++ = 0;
    for (j = 1; j < tblsize; j++) *sinp++ = sin(arg * (MY_TYPE) j);
    _sintbl[m / 2] = 0;
    maxfftsize = m;
  }
  n = maxfftsize / m;
  sinp = _sintbl;
  cosp = _sintbl + maxfftsize / 4;
  xp = x;
  yp = y;
  xq = xp + m;
  yq = yp + m;
  *(xp + mv2) = *xp - *yp;
  *xp = *xp + *yp;
  *(yp + mv2) = *yp = 0;
  for (i = mv2, j = mv2 - 2; --i; j -= 2) {
    ++xp;
    ++yp;
    sinp += n;
    cosp += n;
    yt = *yp + *(yp + j);
    xt = *xp - *(xp + j);
    *(--xq) = (*xp + *(xp + j) + *cosp * yt - *sinp * xt) * 0.5;
    *(--yq) = (*(yp + j) - *yp + *sinp * yt + *cosp * xt) * 0.5;
  }
  xp = x + 1;
  yp = y + 1;
  xq = x + m;
  yq = y + m;
  for (i = mv2; --i;) {
    *xp++ = *(--xq);
    *yp++ = -(*(--yq));
  }
  return (0);
}

// Q21
static MY_TYPE *hanning(MY_TYPE *w, const int leng) {
  int i;
  MY_TYPE arg;
  MY_TYPE *p;
  arg = 2.0 * PI / (leng - 1);
  for (p = w, i = 0; i < leng; i++)
    *p++ = 0.5 * (1.0 - cos(i * arg));
  return (w);
}

// Q12
void autocorrelation(MY_TYPE* x, int Nx, MY_TYPE* y, int Ny) {
  for (int n = 0; n < Ny; n++) {
    y[n] = 0;
    for (int k = n; k < Nx; k++) {
      y[n] += x[k] * x[k - n];
    }
  }
}

// Q13
int find_second_max(MY_TYPE* autocorr, int N, int min_lag, int max_lag) {
  if (min_lag < 1) min_lag = 1;
  if (max_lag >= N) max_lag = N - 1;
  int second_max_index = 0;
  MY_TYPE max_value = -1.0;
  for (int i = min_lag; i < max_lag; i++) {
    if (autocorr[i] > autocorr[i-1] && autocorr[i] > autocorr[i+1]) {
        if (autocorr[i] > max_value) {
            max_value = autocorr[i];
            second_max_index = i;
        }
    }
  }
  return second_max_index;
}

// Q8
int write_buff_dump(MY_TYPE* buff, const int n_buff, MY_TYPE* buff_dump, const int n_buff_dump, int* ind_dump) {
  int i = 0;
  for (i = 0; i < n_buff; i++) {
    if (*ind_dump < n_buff_dump) {
      buff_dump[*ind_dump] = buff[i];
      (*ind_dump)++;
    } else break;
  }
  return i;
}

// Q19
MY_TYPE hzToMidi(MY_TYPE freq) {
    if (freq <= 0) return 0;
    return 12.0 * log2(freq / 440.0) + 69.0;
}
MY_TYPE midiToHz(MY_TYPE midi) {
    return 440.0 * pow(2.0, (midi - 69.0) / 12.0);
}

// Q3c : structure de données partagée entre main() et le callback inout(),
// transmise par l'argument userData de openStream().
typedef struct mystruct {
  // Q4 / Q5 / Q6 : fichier audio d'entrée (NULL = entrée microphone)
  MY_TYPE *fileBuffer;
  long fileLength;
  long fileIndex;

  unsigned int fs;
  unsigned int channels;
  unsigned int buffer_frames;   // taille de buffer réellement retenue par openStream()
  MY_TYPE *input_mono;          // buffer d'entrée mono (fichier ou 1er canal du micro)

  // Q20 : buffer circulaire d'analyse
  MY_TYPE *circular_buffer;
  int circular_buffer_size;
  int circular_buffer_index;
  MY_TYPE *analysis_buffer;     // contenu du buffer circulaire remis dans l'ordre chronologique

  // Q12 / Q13 : autocorrélation et plage de recherche de f0
  MY_TYPE *autocorr_temp;
  int min_lag;
  int max_lag;

  // Q15 / Q16 : analyse harmonique
  int n_fft;
  int max_harmonics;
  MY_TYPE *fft_real;
  MY_TYPE *fft_imag;
  MY_TYPE *current_harmo_amps;

  // Q18 : phase de chaque harmonique, conservée d'un buffer à l'autre
  MY_TYPE *phase_buffer;

  // Q19 : pas de quantification de l'autotune (en demi-tons)
  double semitone_step;

  // Q21 : synthèse fenêtrée et overlap-add
  MY_TYPE *synthesis_buffer;
  MY_TYPE *overlap_buffer;
  MY_TYPE *hanning_window;
  int synthesis_window_size;

  // Q7 / Q8 / Q11 / Q19 : buffers de dump
  MY_TYPE *dumpBufferInput;
  int dumpBufferInputSize;
  int dumpIndexInput;

  MY_TYPE *dumpBufferOutput;
  int dumpBufferOutputSize;
  int dumpIndexOutput;

  MY_TYPE *dumpBufferF0Raw;     // f0 mesurée (avant autotune)
  int dumpBufferF0RawSize;
  int dumpIndexF0Raw;

  MY_TYPE *dumpBufferF0;        // f0 après autotune
  int dumpBufferF0Size;
  int dumpIndexF0;
}* mystruct_t;

void usage( void ) {
  std::cout << "\nusage: duplex N fs <iDev> <oDev> <iOff> <oOff> <file.bin>\n";
  std::cout << "    N       = nombre de canaux\n";
  std::cout << "    fs      = fréquence d'échantillonnage (Hz)\n";
  std::cout << "    iDev    = périphérique d'entrée (0 = défaut)\n";
  std::cout << "    oDev    = périphérique de sortie (0 = défaut)\n";
  std::cout << "    iOff    = premier canal d'entrée (défaut 0)\n";
  std::cout << "    oOff    = premier canal de sortie (défaut 0)\n";
  std::cout << "    file.bin (optionnel) = fichier d'entrée en double 64 bits ;\n";
  std::cout << "               sans fichier, l'entrée microphone est utilisée.\n\n";
  exit( 0 );
}

// Libère toute la mémoire allouée dans main() (les pointeurs non alloués valent NULL).
void free_data(mystruct_t d) {
  delete[] d->fileBuffer;
  delete[] d->input_mono;
  delete[] d->circular_buffer; delete[] d->analysis_buffer;
  delete[] d->autocorr_temp;
  delete[] d->fft_real; delete[] d->fft_imag;
  delete[] d->current_harmo_amps; delete[] d->phase_buffer;
  delete[] d->synthesis_buffer; delete[] d->overlap_buffer; delete[] d->hanning_window;
  delete[] d->dumpBufferInput; delete[] d->dumpBufferOutput;
  delete[] d->dumpBufferF0Raw; delete[] d->dumpBufferF0;
  delete d;
  if (_sintbl != 0) { free(_sintbl); _sintbl = 0; maxfftsize = 0; }
}

// Écrit un buffer de dump sur disque au format binaire (double 64 bits, sans en-tête).
void write_dump_file(const char* filename, MY_TYPE* buff, int n) {
  FILE *f = fopen(filename, "wb");
  if (f == NULL) { std::cerr << "Impossible d'écrire " << filename << "\n"; return; }
  fwrite(buff, sizeof(MY_TYPE), n, f);
  fclose(f);
}

int inout( void *outputBuffer, void *inputBuffer, unsigned int nBufferFrames,
           double streamTime, RtAudioStreamStatus status, void* data)
{
  (void)streamTime; (void)status;

  // Q3b : les arguments génériques void* sont convertis vers leur type réel
  mystruct_t mydata = (mystruct_t) data;
  MY_TYPE* in = (MY_TYPE *)inputBuffer;
  MY_TYPE* out = (MY_TYPE *)outputBuffer;
  MY_TYPE* x = mydata->input_mono;
  unsigned int nch = mydata->channels;

  // Q5 / Q6 : entrée simulée par le fichier, lu en boucle échantillon par échantillon
  if (mydata->fileBuffer != NULL) {
    for (unsigned int i = 0; i < nBufferFrames; i++) {
      x[i] = mydata->fileBuffer[mydata->fileIndex];
      mydata->fileIndex = (mydata->fileIndex + 1) % mydata->fileLength;
    }
  } else {
    // Entrée microphone : buffer entrelacé, on garde le premier canal
    for (unsigned int i = 0; i < nBufferFrames; i++) x[i] = in[i * nch];
  }

  // Q8 : dump du signal d'entrée
  write_buff_dump(x, nBufferFrames, mydata->dumpBufferInput, mydata->dumpBufferInputSize, &mydata->dumpIndexInput);

  // Q20 : écriture des N nouveaux échantillons dans le buffer circulaire...
  for (unsigned int i = 0; i < nBufferFrames; i++) {
      mydata->circular_buffer[mydata->circular_buffer_index] = x[i];
      mydata->circular_buffer_index = (mydata->circular_buffer_index + 1) % mydata->circular_buffer_size;
  }
  // ... puis recopie dans l'ordre chronologique (du plus ancien au plus récent)
  int read_idx = mydata->circular_buffer_index;
  for (int i = 0; i < mydata->circular_buffer_size; i++) {
      mydata->analysis_buffer[i] = mydata->circular_buffer[(read_idx + i) % mydata->circular_buffer_size];
  }

  // Détection de silence : énergie RMS du buffer courant
  MY_TYPE energy = 0.0;
  for (unsigned int i = 0; i < nBufferFrames; i++) energy += x[i] * x[i];
  energy = sqrt(energy / nBufferFrames);

  MY_TYPE f0 = 0.0;
  if (energy > SILENCE_THRESHOLD) {
      // Q12 : demi-autocorrélation (Algorithme 2), calculée uniquement jusqu'au
      // plus grand décalage utile (max_lag) pour alléger le callback
      int n_lags = mydata->max_lag + 1;
      autocorrelation(mydata->analysis_buffer, mydata->circular_buffer_size,
                      mydata->autocorr_temp, n_lags);
      // Q13 : second maximum cherché dans la plage [fs/MAX_FREQ, fs/MIN_FREQ]
      int lag = find_second_max(mydata->autocorr_temp, n_lags, mydata->min_lag, mydata->max_lag);
      if (lag > 0) f0 = (MY_TYPE)mydata->fs / (MY_TYPE)lag;
  }

  // Q19 : autotune = f0 en demi-tons (MIDI), arrondie au multiple de semitone_step, puis retour en Hz
  MY_TYPE f0_tuned = 0.0;
  if (f0 > 0) {
      MY_TYPE midi_val = hzToMidi(f0);
      f0_tuned = midiToHz(round(midi_val / mydata->semitone_step) * mydata->semitone_step);
  }

  // Q12 / Q19 : dump de f0 avant et après autotune (une valeur par buffer)
  write_buff_dump(&f0, 1, mydata->dumpBufferF0Raw, mydata->dumpBufferF0RawSize, &mydata->dumpIndexF0Raw);
  write_buff_dump(&f0_tuned, 1, mydata->dumpBufferF0, mydata->dumpBufferF0Size, &mydata->dumpIndexF0);

  // Q16 : DFT du buffer d'analyse (complété par des zéros jusqu'à n_fft si besoin)
  for (int i = 0; i < mydata->n_fft; i++) {
      if (i < mydata->circular_buffer_size) mydata->fft_real[i] = mydata->analysis_buffer[i];
      else mydata->fft_real[i] = 0.0;
      mydata->fft_imag[i] = 0.0;
  }
  fftr(mydata->fft_real, mydata->fft_imag, mydata->n_fft);

  for (int h = 0; h < mydata->max_harmonics; h++) mydata->current_harmo_amps[h] = 0.0;
  if (f0 > 0) {
      MY_TYPE bin_width = (MY_TYPE)mydata->fs / mydata->n_fft;
      // Un cosinus d'amplitude A sur L échantillons donne un pic de A*L/2 :
      // on normalise par la longueur L du signal analysé (et non par n_fft,
      // qui peut être plus grand en cas de zero-padding)
      MY_TYPE norm_factor = 2.0 / mydata->circular_buffer_size;
      for (int h = 1; h <= mydata->max_harmonics; h++) {
          MY_TYPE target_freq = h * f0;
          if (target_freq >= mydata->fs / 2.0) break;
          // Q15 : bin de DFT le plus proche de h*f0 : round(h*f0 * n_fft / fs)
          int bin = (int)(target_freq / bin_width + 0.5);
          if (bin < mydata->n_fft / 2) {
              MY_TYPE mag = sqrt(pow(mydata->fft_real[bin], 2) + pow(mydata->fft_imag[bin], 2));
              mydata->current_harmo_amps[h-1] = mag * norm_factor;
          }
      }
  }

  // Q17 : synthèse additive de la trame (2N échantillons avec overlap-add, N sans)
  int synthSize = mydata->synthesis_window_size;
  MY_TYPE* synth = mydata->synthesis_buffer;
  for (int i = 0; i < synthSize; i++) synth[i] = 0.0;

  if (f0_tuned > 0) {
      // h : indice de l'harmonique (fréquence h * f0_tuned)
      for (int h = 1; h <= mydata->max_harmonics; h++) {
          MY_TYPE amp = mydata->current_harmo_amps[h-1];
          if (amp > 0) {
              MY_TYPE phase_inc = 2.0 * PI * h * f0_tuned / mydata->fs;   // incrément de phase par échantillon
#if USE_PHASE
              // Q18 : on repart de la phase atteinte à la fin du buffer précédent
              MY_TYPE phase = mydata->phase_buffer[h-1];
#else
              // Q17 : sans phase, chaque buffer repart d'une phase nulle (discontinuités)
              MY_TYPE phase = 0.0;
#endif
              // i : indice de l'échantillon dans la trame de synthèse
              for (int i = 0; i < synthSize; i++) {
                  synth[i] += amp * cos(phase + i * phase_inc);
              }
              // Q18 : la trame suivante commence N échantillons plus tard (pas d'avancement = N)
              mydata->phase_buffer[h-1] += nBufferFrames * phase_inc;
              mydata->phase_buffer[h-1] = fmod(mydata->phase_buffer[h-1], 2.0 * PI);
          }
      }
  }

#if USE_OLA
  // Q21 : fenêtrage de Hanning de la trame de synthèse (2N échantillons)
  for (int i = 0; i < synthSize; i++) synth[i] *= mydata->hanning_window[i];
#endif

  for (unsigned int i = 0; i < nBufferFrames; i++) {
#if USE_OLA
      // Q21 : overlap-add = 1re moitié de la trame courante + 2de moitié de la trame précédente
      MY_TYPE y = synth[i] + mydata->overlap_buffer[i];
      mydata->overlap_buffer[i] = synth[i + nBufferFrames];
#else
      MY_TYPE y = synth[i];
#endif
      // Écrêtage dans [-1, 1] pour protéger les oreilles
      if (y > 1.0) y = 1.0;
      if (y < -1.0) y = -1.0;

      // Q11 : dump du signal de sortie
      write_buff_dump(&y, 1, mydata->dumpBufferOutput, mydata->dumpBufferOutputSize, &mydata->dumpIndexOutput);

      // Même signal mono sur tous les canaux de sortie (buffer entrelacé)
      for (unsigned int c = 0; c < nch; c++) out[i * nch + c] = y;
  }

  return 0;
}

int main( int argc, char *argv[] )
{
  unsigned int channels, fs, oDevice = 0, iDevice = 0, iOffset = 0, oOffset = 0;

  if ( argc < 3 ) usage();

  RtAudio adac;
  if ( adac.getDeviceCount() < 1 ) {
    std::cout << "\nAucun périphérique audio trouvé !\n";
    exit( 1 );
  }

  channels = (unsigned int) atoi(argv[1]);
  fs = (unsigned int) atoi(argv[2]);
  if ( argc > 3 ) iDevice = (unsigned int) atoi(argv[3]);
  if ( argc > 4 ) oDevice = (unsigned int) atoi(argv[4]);
  if ( argc > 5 ) iOffset = (unsigned int) atoi(argv[5]);
  if ( argc > 6 ) oOffset = (unsigned int) atoi(argv[6]);
  // Fichier d'entrée optionnel : sans fichier, on traite l'entrée microphone
  const char* audioFilePath = ( argc > 7 ) ? argv[7] : NULL;

  if ( channels < 1 || fs == 0 ) usage();

  // Q3a : paramètres de configuration du flux audio et de l'algorithme
  unsigned int bufferFrames = 256;
  int circularBufferSize = 1024;
  double autotuneStep = 3.0;    // Q19 : pas de quantification en demi-tons (3 = valeur retenue dans le rapport)
  int maxHarmonics = 50;

  RtAudio::StreamParameters iParams, oParams;
  iParams.nChannels = channels; iParams.firstChannel = iOffset;
  oParams.nChannels = channels; oParams.firstChannel = oOffset;

  if ( iDevice == 0 ) iParams.deviceId = adac.getDefaultInputDevice(); else iParams.deviceId = iDevice;
  if ( oDevice == 0 ) oParams.deviceId = adac.getDefaultOutputDevice(); else oParams.deviceId = oDevice;

  RtAudio::StreamOptions options;

  // Q3c : new mystruct() initialise tous les champs à 0 / NULL
  mystruct_t mydata = new mystruct();
  mydata->fs = fs;
  mydata->channels = channels;
  mydata->semitone_step = autotuneStep;
  mydata->max_harmonics = maxHarmonics;

  // Q4 : le fichier est chargé en entier dans main(), avant le lancement du flux :
  // les accès disque sont lents et non déterministes, ils n'ont pas leur place dans le callback.
  if ( audioFilePath != NULL ) {
    FILE *file = fopen(audioFilePath, "rb");
    if ( file == NULL ) {
      std::cerr << "Impossible d'ouvrir " << audioFilePath << "\n";
      free_data(mydata);
      return 1;
    }
    fseek(file, 0, SEEK_END);
    mydata->fileLength = ftell(file) / sizeof(MY_TYPE);
    fseek(file, 0, SEEK_SET);
    if ( mydata->fileLength > 0 ) {
      mydata->fileBuffer = new MY_TYPE[mydata->fileLength];
      size_t nRead = fread(mydata->fileBuffer, sizeof(MY_TYPE), mydata->fileLength, file);
      if ( nRead != (size_t)mydata->fileLength ) mydata->fileLength = 0;
    }
    fclose(file);
    if ( mydata->fileLength <= 0 ) {
      std::cerr << "Fichier vide ou illisible : " << audioFilePath << "\n";
      free_data(mydata);
      return 1;
    }
    mydata->fileIndex = 0;
    std::cout << "Entrée : fichier " << audioFilePath << "\n";
  } else {
    std::cout << "Entrée : microphone\n";
  }

  // Q20 : buffer circulaire et buffer d'analyse
  mydata->circular_buffer_size = circularBufferSize;
  mydata->circular_buffer = new MY_TYPE[circularBufferSize]();
  mydata->circular_buffer_index = 0;
  mydata->analysis_buffer = new MY_TYPE[circularBufferSize]();

  // Q13 : plage de recherche de f0 convertie en décalages (bornée par la taille du buffer)
  mydata->min_lag = (int)(fs / MAX_FREQ);
  mydata->max_lag = (int)(fs / MIN_FREQ);
  if ( mydata->min_lag < 1 ) mydata->min_lag = 1;
  if ( mydata->max_lag > circularBufferSize - 1 ) mydata->max_lag = circularBufferSize - 1;
  mydata->autocorr_temp = new MY_TYPE[circularBufferSize]();

  // Q16 : buffers de la FFT
  mydata->n_fft = get_nextpow2(circularBufferSize);
  mydata->fft_real = new MY_TYPE[mydata->n_fft]();
  mydata->fft_imag = new MY_TYPE[mydata->n_fft]();
  // fftr() alloue sa table de sinus au premier appel : on l'appelle une fois ici
  // pour éviter une allocation mémoire dans le callback temps réel.
  fftr(mydata->fft_real, mydata->fft_imag, mydata->n_fft);

  // Q17 / Q18 : amplitudes et phases des harmoniques
  mydata->current_harmo_amps = new MY_TYPE[maxHarmonics]();
  mydata->phase_buffer = new MY_TYPE[maxHarmonics]();

  // Q7 : buffers de dump audio (5 s), alloués dans main() car une allocation
  // mémoire est non déterministe et ne doit pas être faite dans le callback.
  int dumpSize = 5 * fs;
  mydata->dumpBufferInput = new MY_TYPE[dumpSize]();
  mydata->dumpBufferInputSize = dumpSize;
  mydata->dumpIndexInput = 0;
  mydata->dumpBufferOutput = new MY_TYPE[dumpSize]();
  mydata->dumpBufferOutputSize = dumpSize;
  mydata->dumpIndexOutput = 0;

  // Q3a : openStream() configure le flux et peut modifier bufferFrames
  if ( adac.openStream( &oParams, &iParams, FORMAT, fs, &bufferFrames, &inout, mydata, &options ) ) {
    std::cerr << adac.getErrorText() << "\n";
    free_data(mydata);
    return 1;
  }

  // Les buffers dont la taille dépend de bufferFrames sont alloués APRÈS openStream(),
  // avec la valeur réellement retenue par le driver (le callback n'est pas encore appelé).
  mydata->buffer_frames = bufferFrames;
  mydata->input_mono = new MY_TYPE[bufferFrames]();

  // Q21 : trame de synthèse de 2N échantillons (recouvrement 50 %) avec overlap-add, N sans
#if USE_OLA
  mydata->synthesis_window_size = 2 * bufferFrames;
#else
  mydata->synthesis_window_size = bufferFrames;
#endif
  mydata->synthesis_buffer = new MY_TYPE[mydata->synthesis_window_size]();
  mydata->overlap_buffer = new MY_TYPE[bufferFrames]();
  // Fenêtre de Hanning périodique : on calcule une fenêtre symétrique de longueur L+1
  // et on n'utilise que ses L premiers points. La somme de deux fenêtres décalées de L/2
  // vaut alors exactement 1, l'overlap-add ne module pas l'amplitude.
  mydata->hanning_window = new MY_TYPE[mydata->synthesis_window_size + 1]();
  hanning(mydata->hanning_window, mydata->synthesis_window_size + 1);

  // Q12 / Q19 : dumps de f0 (une valeur par buffer, sur 5 s)
  int f0DumpSize = (5 * fs) / bufferFrames + 1;
  mydata->dumpBufferF0Raw = new MY_TYPE[f0DumpSize]();
  mydata->dumpBufferF0RawSize = f0DumpSize;
  mydata->dumpIndexF0Raw = 0;
  mydata->dumpBufferF0 = new MY_TYPE[f0DumpSize]();
  mydata->dumpBufferF0Size = f0DumpSize;
  mydata->dumpIndexF0 = 0;

  if ( adac.startStream() ) {
    std::cerr << adac.getErrorText() << "\n";
    if ( adac.isStreamOpen() ) adac.closeStream();
    free_data(mydata);
    return 1;
  }

  // Q3e : main() se bloque ici en attendant Entrée pendant que le callback tourne.
  // Sans cette ligne, le programme arrêterait le flux immédiatement.
  char input;
  std::cout << "Autotune en cours (buffer = " << bufferFrames << " échantillons)... appuyez sur Entrée pour arrêter.\n";
  std::cin.get(input);

  if ( adac.isStreamRunning() ) adac.stopStream();

  // Q9 : écriture des dumps sur disque dans main(), après l'arrêt du flux :
  // les écritures de fichiers sont bloquantes et ne doivent pas être faites dans le callback.
  write_dump_file("Q21_in_Original.bin", mydata->dumpBufferInput, mydata->dumpIndexInput);
  write_dump_file("Q21_out_Final.bin", mydata->dumpBufferOutput, mydata->dumpIndexOutput);
  write_dump_file("Q21_f0_Original.bin", mydata->dumpBufferF0Raw, mydata->dumpIndexF0Raw);
  write_dump_file("Q21_f0_Final.bin", mydata->dumpBufferF0, mydata->dumpIndexF0);

  if ( adac.isStreamOpen() ) adac.closeStream();
  free_data(mydata);

  return 0;
}
