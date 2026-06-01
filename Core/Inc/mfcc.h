#ifndef MFCC_H
#define MFCC_H

#include <stdint.h>

/* Audio input format */
#define SAMPLE_RATE         16000
#define AUDIO_INPUT_SEC     2
#define PCM_LEN_1S          16000
#define PCM_LEN_2S          32000

/* KWS windowing over 2-second input */
#define KWS_WINDOW_LEN      PCM_LEN_1S      /* 1 second */
#define KWS_WINDOW_STEP     8000            /* 0.5 second */
#define KWS_NUM_WINDOWS     3               /* 0-1s, 0.5-1.5s, 1-2s */

/* MFCC frame settings */
#define FRAME_LEN           640             /* 40 ms at 16 kHz */
#define FRAME_STEP          320             /* 20 ms at 16 kHz */
#define NUM_FRAMES          49

/* MFCC parameters */
#define N_FFT               1024
#define N_MELS              40
#define N_MFCC              10

#define MFCC_FEATURE_LEN    (NUM_FRAMES * N_MFCC)       /* 490 */
#define MFCC_2S_FEATURE_LEN (KWS_NUM_WINDOWS * MFCC_FEATURE_LEN) /* 1470 */

void MFCC_Init(void);

/* Extract MFCC from exactly 1 second of int16 PCM. Output length = 490. */
void MFCC_ExtractFloat(const int16_t *pcm_input_1s, float *mfcc_output);

/* Optional helper: extract 3 windows from 2 seconds into one 1470-float array.
 * For low-RAM real-time use, prefer calling MFCC_ExtractFloat() per window.
 */
void MFCC_ExtractFloat2s(const int16_t *pcm_input_2s, float *mfcc_output_2s);

void MFCC_Quantize(const float *mfcc_float,
                   int8_t *mfcc_int8,
                   uint32_t feature_len,
                   float scale,
                   int zero_point);

#endif
