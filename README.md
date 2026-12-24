# Codec2-mod

A small, fast implementation of the Codec2 speech codec's 3200 bps mode for microcontrollers, mainly Cortex-M4F.

- **Compatible:** produces the same bitstream as the reference Codec2, and works with unmodified Codec2 encoders and decoders
- **Fast:** encodes 3.7x and decodes 3.3x faster than the reference on an STM32F411
- **Small:** 24 KiB of flash instead of 167 KiB, and about a third of the RAM when only transmitting or receiving
- **Embedded-friendly:** no heap use of its own, no double-precision arithmetic, separate encoder and decoder

Only the 3200 bps mode is supported. Other Codec2 modes were intentionally left out.

## Usage

Add `src/*.c` to your project and `inc/` to its include paths. A frame is 160 samples (20 ms at 8 kHz, 16-bit) or 8 bytes.

The encoder and the decoder are independent. The caller owns their states, which can be static or allocated.
A half-duplex radio needs only one of them at a time, and initialization is short enough to do it at every start of transmission or reception:

```c
#include "codec2_mod.h"

/* TX */
codec2_encoder_t *enc = malloc(sizeof(*enc));
codec2_encoder_init(enc);
codec2_encode(enc, encoded, speech); /* for every frame */
free(enc);

/* RX */
codec2_decoder_t *dec = malloc(sizeof(*dec));
codec2_decoder_init(dec);
codec2_decode(dec, speech, encoded); /* for every frame */
free(dec);
```

If both are needed, `codec2_t` holds the two together:

```c
static codec2_t c2;

codec2_init(&c2);
codec2_encode(&c2.encoder, encoded, speech);
codec2_decode(&c2.decoder, speech, encoded);
```

Do not move or copy a state after initialization, because it contains pointers to itself.

In the reference Codec2, `codec2_create(CODEC2_MODE_3200)` allocates one state for both directions, and `codec2_destroy()` frees it.
Codec2-mod has neither function. The argument order of `codec2_encode()` and `codec2_decode()` is the same.

### Build options

Two options select where the window and FFT tables come from. On an STM32F411RE:

| Option                      | Tables                             | Encoder / decoder state | Encoder / decoder init | Encode / decode, avg | Flash    |
|-----------------------------|------------------------------------|-------------------------|------------------------|----------------------|----------|
| (default)                   | read directly from flash           | 14.8 / 10.2 KiB         | 0.90 / 0.08 ms         | 3.88 / 4.40 ms       | 23.9 KiB |
| `C2M_FFT_TABLES_IN_FLASH=0` | copied from flash into every state | 17.8 / 16.2 KiB         | 1.03 / 0.28 ms         | 3.88 / 4.30 ms       | 25.4 KiB |
| `C2M_COMPUTE_TABLES=1`      | calculated at init                 | 17.8 / 16.2 KiB         | 2.91 / 2.87 ms         | 3.88 / 4.30 ms       | 21.6 KiB |

- `C2M_FFT_TABLES_IN_FLASH=0` can help on targets that run from slow flash, such as external flash. The output is the same.
- `C2M_COMPUTE_TABLES=1` takes the least flash, but the bitstream then depends on the C library's `cosf()` and `sinf()`.
  With newlib, a few bits differ from the reference. They are still valid frames for any decoder.

> [!IMPORTANT]
> Both options change the size of the states. Define them for the whole project, not only for the codec's files.

No special compiler flags are needed. `-fsingle-precision-constant` (used by OpenRTX) is safe.
`-ffast-math` would change the bitstream, so the build stops with an error if it is on.

## Performance

STM32F411RE at 100 MHz, FPU enabled, *-Os*, newlib-nano, KISS FFT in all builds.
150 frames of `hts1a` (Codec2's standard test sample), timed per frame with the DWT cycle counter. One frame lasts 20 ms.

|                           | Reference Codec2     | Codec2-mod     |
|---------------------------|----------------------|----------------|
| Encoder init              | 18.07 ms<sup>1</sup> | 0.90 ms        |
| Decoder init              | 18.06 ms<sup>1</sup> | 0.08 ms        |
| Encode, avg / max         | 14.50 / 17.35 ms     | 3.88 / 4.29 ms |
| Decode, avg / max         | 14.71 / 17.97 ms     | 4.40 / 5.57 ms |
| Encode speedup (avg)      | 1x                   | 3.7x           |
| Decode speedup (avg)      | 1x                   | 3.3x           |
| CPU load, enc + dec (avg) | 146.0 %              | 41.3 %         |

At this clock the reference cannot encode and decode simultaneously in real time. Codec2-mod can, and needs less than half of the CPU time
even in the worst case (9.9 ms of 20 ms).

## Memory usage

Same target and build settings:

|                                          | Reference Codec2            | Codec2-mod |
|------------------------------------------|-----------------------------|------------|
| Flash (code + constant data)<sup>2</sup> | 167.2 KiB                   | 23.9 KiB   |
| Encoder state                            | 30.0 KiB<sup>3</sup> (heap) | 14.8 KiB   |
| Decoder state                            | (same instance)<sup>3</sup> | 10.2 KiB   |
| Stack, encoder init                      | 8.5 KiB                     | 0.2 KiB    |
| Stack, decoder init                      | 8.5 KiB                     | < 0.1 KiB  |
| Stack, `codec2_encode()`                 | 14.1 KiB                    | 1.0 KiB    |
| Stack, `codec2_decode()`                 | 14.4 KiB                    | 5.1 KiB    |
| **RAM, encoder only**                    | 44 KiB                      | 15.8 KiB   |
| **RAM, decoder only**                    | 44 KiB                      | 15.3 KiB   |
| **RAM, both**                            | 44 KiB                      | 30 KiB     |

RAM is the state plus the deepest stack.

<sup>1</sup> The reference has a single `codec2_create()` for both directions. The time includes the heap allocation and freeing the previous instance with `codec2_destroy()`.  
<sup>2</sup> From the linker map files. Includes the parts of libm, of the soft-float library and (for the reference) of the heap allocator that the codec pulls in.
The reference cannot link only the 3200 bps mode, because `codec2_create()` refers to all modes.  
<sup>3</sup> One instance holds both the encoder and the decoder state. The figure includes the allocator's overhead.

## Compatibility

The meaning, width and order of all bit fields in a frame are those of Codec2 3200. The encoder's output was compared bit by bit with `c2enc 3200`
of the reference, built on x86-64 with glibc. With the default build options:

| Codec2-mod on | Test material          | Bits that differ |
|---------------|------------------------|------------------|
| STM32F411RE   | `hts1a`, 150 frames    | 0 of 9,600       |
| x86-64        | speech, 187,500 frames | 4 of 12,000,000  |

The 4 bits come from the FFT: Codec2-mod uses one for real input, which rounds differently from the reference's complex one.

Decoded audio is not required to match the reference sample by sample.

## How it works

- **No doubles:** each double-precision expression of the reference is replaced by a single-precision one that gives the same result (`inc/exactf.h`), verified for every float in the range that the codec uses
- **Constant tables:** the reference computes its windows and FFT tables with the C library's `cosf()` and `sinf()`, whose rounding differs between libraries, enough to change bits.
  Codec2-mod stores the values that glibc returns (`src/tables.c`), unless `C2M_COMPUTE_TABLES` is set
- **Shorter FFTs:** inputs that are always zero are skipped
- **One mode only:** variables, code paths and state that the 3200 bps mode does not need are removed

## Branches

- `main`: floating-point version, for cores with a single-precision FPU
- [`fixed-point`](https://github.com/M17-Project/Codec2-mod/tree/fixed-point): integer-only version, for cores without an FPU or when RAM is tight.
  Same API and bitstream format, but about 0.18 % of the encoder's output bits differ from the reference
- `split-no-doubles`: the same code as `main`, kept for projects that follow it

Other branches may contain experiments, potentially with a modified bitstream.

## Plans

- Quantizer experiments (energy, pitch, LSPs)
- Improved excitation models
- Decoder-side enhancements that do not modify the bitstream (e.g. external neural networks)
- Staying suitable for embedded and low-power targets

## Important notice: derivative work

> [!NOTE]
> **This is a derivative work.**

This code is based heavily and directly on the Codec2 speech codec by venerable David Rowe, VK5DGR<sup>[1](https://github.com/drowe67) [2](https://www.qrz.com/db/VK5DGR)</sup> et al.

Original project:
- https://github.com/drowe67/codec2

Large portions of the code, algorithms, constants, and overall design originate from Codec2 and remain recognizably derived from it.  
All original credit for the Codec2 design, algorithms, and implementation belongs to David Rowe and the Codec2 contributors.

This repository exists to study, understand, optimize, and experimentally extend the Codec2 3200 bps mode.

## License

This project inherits the licensing requirements of Codec2.  
Please refer to the LICENSE file and original Codec2 license for details and ensure compliance when using or redistributing this code.

