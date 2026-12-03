# Autotune temps réel en C++ (RtAudio)

Effet d'autotune temps réel par **analyse / resynthèse additive** : la fréquence fondamentale de la voix est estimée par autocorrélation, arrondie sur une échelle de demi-tons, puis le signal est resynthétisé harmonique par harmonique avec continuité de phase et overlap-add.

Projet réalisé par **Eliott Canville** et **Cusinato** dans le cadre du BE *Traitement du Signal Temps Réel* (SICOM, S9, Grenoble INP – Phelma, 2025-2026).

📄 **[Lire le rapport](report/rapport.pdf)** · 📋 [Énoncé du BE](docs/sujet.pdf)

## Principe

Chaque appel du callback audio `inout()` traite un buffer de `N = 256` échantillons (≈ 5,8 ms à 44,1 kHz) :

```mermaid
flowchart LR
    A["Entrée<br/>micro ou fichier .bin"] --> B["Buffer circulaire<br/>1024 éch."]
    B --> C{"Énergie RMS<br/>&gt; 0,015 ?"}
    C -- non --> Z["f0 = 0<br/>silence"]
    C -- oui --> D["Autocorrélation<br/>2e max entre 80 et 450 Hz"]
    D --> E["f0"]
    E --> F["Autotune<br/>Hz → MIDI, arrondi<br/>par pas de 3 demi-tons"]
    B --> G["FFT<br/>amplitudes des<br/>harmoniques h·f0"]
    F --> H["Synthèse additive<br/>50 harmoniques<br/>phase continue"]
    G --> H
    H --> I["Hanning + overlap-add<br/>trames de 2N"]
    I --> J["Sortie<br/>écrêtée à ±1"]
```

Le buffer circulaire découple la **latence** (buffer d'E/S court) de la **précision d'analyse** (fenêtre longue) ; la mémoire de phase et l'overlap-add suppriment les clics aux jonctions entre buffers.

## Arborescence

```
.
├── src/duplex.cpp          Programme d'autotune, commenté question par question (Q1 à Q21)
├── third_party/rtaudio/    RtAudio 6.0.1 : RtAudio.h/.cpp, audioprobe.cpp, licence
├── data/                   Signaux de test fournis avec le sujet (.bin)
├── scripts/
│   ├── plot_dump.py        Tracé des dumps binaires + export .wav
│   ├── wav2bin.py          Conversion d'un .wav quelconque en entrée pour duplex
│   └── requirements.txt
├── report/rapport.pdf      Rapport final
├── docs/sujet.pdf          Énoncé du BE
├── Makefile
└── LICENSE
```

## Prérequis

- **macOS** : outils de compilation Xcode (`xcode-select --install`). RtAudio utilise CoreAudio.
- **Linux** : `g++`, `make` et les en-têtes ALSA (Debian/Ubuntu : `sudo apt install build-essential libasound2-dev`).
- **Python 3** (facultatif, pour les tracés) : `numpy`, `matplotlib`, `scipy`.

## Compilation

```bash
make
```

Produit `build/duplex` (l'autotune) et `build/audioprobe` (liste des périphériques audio). Sous Linux, `make API=pulse` ou `make API=jack` remplace ALSA par PulseAudio ou JACK.

## Utilisation

```
build/duplex N fs [iDev oDev iOff oOff] [fichier.bin]
```

| Argument | Rôle |
|---|---|
| `N` | nombre de canaux (1) |
| `fs` | fréquence d'échantillonnage (44100) |
| `iDev`, `oDev` | périphériques d'entrée / sortie, `0` = périphérique par défaut (identifiants donnés par `build/audioprobe`) |
| `iOff`, `oOff` | premier canal d'entrée / sortie (0) |
| `fichier.bin` | facultatif : signal d'entrée lu en boucle ; sans fichier, c'est le micro qui est traité |

> ⚠️ Baissez le volume avant le premier lancement. En entrée micro, utilisez un casque pour éviter l'effet Larsen.

**Sur un fichier de test** (les dumps sont écrits dans le dossier courant, ici `out/`) :

```bash
mkdir -p out && (cd out && ../build/duplex 1 44100 0 0 0 0 ../data/F01_a3_s100_v04.bin)
```

**Au micro, en temps réel :**

```bash
build/duplex 1 44100
```

Appuyez sur **Entrée** pour arrêter. Les 5 premières secondes sont alors écrites en binaire (double 64 bits, sans en-tête) :

| Fichier | Contenu |
|---|---|
| `Q21_in_Original.bin` | signal d'entrée |
| `Q21_out_Final.bin` | signal autotuné |
| `Q21_f0_Original.bin` | f0 mesurée, une valeur par buffer |
| `Q21_f0_Final.bin` | f0 après autotune |

### Tracer les résultats

```bash
python3 -m venv .venv && source .venv/bin/activate && pip install -r scripts/requirements.txt
```

```bash
python scripts/plot_dump.py out/Q21_out_Final.bin 44100 256
```

```bash
python scripts/plot_dump.py out/Q21_f0_Final.bin 44100 256
```

Le type de tracé est déduit du nom du fichier (`f0` donne un suivi de f0, sinon un signal audio, exporté aussi en `.wav`). Le dernier argument est la taille du buffer, c'est-à-dire le pas temporel entre deux valeurs de f0.

### Utiliser son propre enregistrement

```bash
python scripts/wav2bin.py mon_enregistrement.wav out/mon_enregistrement.bin
```

Le signal est converti en mono et rééchantillonné à 44,1 kHz si besoin, avec la même normalisation que les fichiers de `data/`.

## Paramètres

Tous les réglages sont en tête de `src/duplex.cpp` (`#define`) ou au début de `main()` :

| Paramètre | Valeur | Rôle | Question |
|---|---|---|---|
| `bufferFrames` | 256 | taille du buffer d'E/S, fixe la latence | Q3, Q14 |
| `circularBufferSize` | 1024 | fenêtre d'analyse (autocorrélation, FFT) | Q20 |
| `MIN_FREQ` / `MAX_FREQ` | 80 / 450 Hz | plage de recherche de f0 | Q13 |
| `SILENCE_THRESHOLD` | 0,015 | énergie RMS sous laquelle f0 = 0 | Q12 |
| `maxHarmonics` | 50 | nombre d'harmoniques synthétisées | Q17 |
| `autotuneStep` | 3 | pas de quantification, en demi-tons | Q19 |
| `USE_PHASE` | 1 | synthèse avec continuité de phase | Q18 |
| `USE_OLA` | 1 | fenêtre de Hanning et overlap-add | Q21 |

`src/duplex.cpp` est dans la configuration finale (Q21). Les figures du rapport des questions précédentes s'obtiennent en modifiant ces paramètres : par exemple `USE_PHASE 0` et `USE_OLA 0` pour retrouver les clics de la Q17, ou `bufferFrames = circularBufferSize = 1024` avec `USE_OLA` à 0 puis 1 pour la comparaison de la Q21.

## Où trouver chaque question dans le code

| Questions | Implémentation dans `src/duplex.cpp` |
|---|---|
| Q3 | structure `mystruct` passée par `userData`, format `RTAUDIO_FLOAT64`, rôle de `std::cin.get()` |
| Q4 à Q6 | chargement du fichier dans `main()`, lecture en boucle dans `inout()` |
| Q7 à Q11 | `write_buff_dump()` dans le callback, écriture disque après `stopStream()` |
| Q12, Q13 | `autocorrelation()`, `find_second_max()` sur la plage [80, 450] Hz |
| Q15, Q16 | `fftr()`, amplitude de l'harmonique h au bin `round(h·f0·n_fft/fs)` |
| Q17, Q18 | synthèse additive, mémoire de phase `phase_buffer` |
| Q19 | `hzToMidi()`, `midiToHz()`, arrondi au multiple de `autotuneStep` |
| Q20 | buffer circulaire `circular_buffer`, remis dans l'ordre dans `analysis_buffer` |
| Q21 | `hanning()` sur des trames de 2N, `overlap_buffer` |

Le code a été nettoyé après le rendu : commentaires par question, entrée micro sans fichier, dump de f0 avant et après autotune, aucune allocation dans le callback. L'algorithme est celui décrit dans le rapport.

## Crédits

- Énoncé, signaux de test et fonctions fournies : BE *Autotune*, Traitement du Signal Temps Réel, Grenoble INP – Phelma (O. Perrotin et T. Hueber).
- [RtAudio](https://github.com/thestk/rtaudio) 6.0.1 © Gary P. Scavone, McGill University (voir [`third_party/rtaudio/LICENSE`](third_party/rtaudio/LICENSE)).
- Fonctions `fft()`, `fftr()` et `hanning()` issues de la boîte à outils [SPTK](https://sp-tk.sourceforge.net).

## Licence

Le code du projet (`src/`, `scripts/`, `Makefile`) est distribué sous licence [MIT](LICENSE). RtAudio, l'énoncé et les signaux de test restent la propriété de leurs auteurs respectifs.
