# Codec2-mod

A small, fast implementation of the Codec2 speech codec's 3200 bps mode for microcontrollers.

This is the **fixed-point** version. It uses no floating-point arithmetic at all, so it runs well on cores without an FPU.

- **Compatible:** the same bitstream format as the reference Codec2, works with unmodified Codec2 encoders and decoders
- **Integer only:** no `float`, no `double`, no libm
- **Fast:** about as many instructions on a Cortex-M4 as the floating-point version needs with the FPU
- **Small:** about 17 KiB of flash, 5.6 KiB of RAM to transmit and 4.5 KiB to receive
- **Embedded-friendly:** no heap use of its own, separate encoder and decoder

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

In the reference Codec2, `codec2_create(CODEC2_MODE_3200)` allocates one state for both directions, and `codec2_destroy()` frees it.
Codec2-mod has neither function. The argument order of `codec2_encode()` and `codec2_decode()` is the same.

There are no build options and no special compiler flags are needed. `-mcpu` (or its equivalent) is enough for the compiler to pick the right instructions.
`-O2` makes it faster than `-Os` for 1.7 KiB more flash, and can be set for the codec's files only.

## Which version to use

|                    | `main`                                   | `fixed-point`                     |
|--------------------|------------------------------------------|-----------------------------------|
| Arithmetic         | single-precision float                   | integer                           |
| Encoder's output   | practically identical to the reference   | 0.18 % of the bits differ         |
| Good for           | Cortex-M4F and other cores with an FPU   | any 32-bit core, or the least RAM |

## Performance and memory usage

Cortex-M4, GCC 14.3, newlib-nano. 150 frames of `hts1a` (Codec2's standard test sample). Instructions were counted in an emulator (Unicorn),
they are not clock cycles.

|                               | `main`, with FPU, *-Os* | `fixed-point`, no FPU, *-Os* | `fixed-point`, no FPU, *-O2* |
|-------------------------------|-------------------------|------------------------------|------------------------------|
| Encode a frame, avg / max     | 246k / 275k             | 251k / 280k                  | 218k / 245k                  |
| Decode a frame, avg / max     | 266k / 334k             | 260k / 356k                  | 243k / 331k                  |
| Encoder / decoder init        | 58k / 5k                | 3k / 1k                      | 2k / 1k                      |
| Encoder / decoder state       | 14.8 / 10.2 KiB         | 5.1 / 3.4 KiB                | 5.1 / 3.4 KiB                |
| Stack, encode / decode        | 1.0 / 5.1 KiB           | 0.5 / 1.1 KiB                | 0.6 / 1.1 KiB                |
| Flash, with library functions | 25.8 KiB                | 17.4 KiB                     | 19.1 KiB                     |

`main` gains nothing from *-O2*.

## Compatibility

The meaning, width and order of all bit fields in a frame are those of Codec2 3200. The encoder's output was compared bit by bit on x86-64
with `c2enc 3200` of the reference, and with the reference built in double precision. The material is 187,500 frames (12,000,000 bits) of speech from 40 speakers.

| Encoder                        | Differs from the reference | Differs from the double-precision reference |
|--------------------------------|----------------------------|---------------------------------------------|
| Reference                      | -                          | 16,852 bits (0.14 %)                        |
| Codec2-mod, `main`             | 10 bits                    | 16,860 bits (0.14 %)                        |
| Codec2-mod, `fixed-point`      | 21,014 bits (0.18 %)       | 5,560 bits (0.05 %)                         |

The fixed-point encoder is closer to the exact result than the reference is. Most of the bits that differ come from rounding errors
of the reference's single-precision LPC analysis. They are valid frames for any decoder.

The output does not depend on the CPU or the compiler. It was checked to be identical on x86-64 and on an emulated Cortex-M4.

Decoded audio is not required to match the reference sample by sample.

## How it works

- **LSP quantization without `acos()`:** all borders between the quantizer's levels are multiples of 12.5 Hz, so the roots are compared directly with a table of cosines
- **Radix-4 FFT with 16-bit twiddle factors:** one product takes one instruction on a Cortex-M4
- **No FFT in the decoder:** the spectrum of the LPC filter and the sum of the harmonics are calculated directly
- **Constant tables:** all windows and tables are read from flash, the states hold only signals
- **Logarithmic energies and amplitudes:** no square roots

## Branches

- `main`: floating-point version
- `split-no-doubles`: the same code as `main`, kept for projects that follow it
- `fixed-point`: this version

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

The fixed-point version also uses work of:
- [codec2-vhf](https://github.com/imostlylurk/codec2-vhf), a fixed-point version of Codec2-mod: number formats, split multiplication, integer LSP search
- the DM32 decoder by Henri Lavikainen, OH6HL: decoding without FFTs

This repository exists to study, understand, optimize, and experimentally extend the Codec2 3200 bps mode.

## License

This project inherits the licensing requirements of Codec2.  
Please refer to the LICENSE file and original Codec2 license for details and ensure compliance when using or redistributing this code.

