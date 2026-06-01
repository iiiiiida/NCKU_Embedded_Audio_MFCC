#include "mfcc.h"

#include <stdint.h>
#include <math.h>
#include "arm_math.h"

#define PRE_EMPHASIS 0.97f
#define MFCC_PI      3.14159265358979323846f
#define EPSILON      1e-6f

static float hamming_window[FRAME_LEN];
static float frame_buffer[N_FFT];
static float fft_output[N_FFT];
static float power_spectrum[N_FFT / 2 + 1];
static float mel_energy[N_MELS];
static float dct_matrix[N_MFCC][N_MELS];
static int mel_bin_points[N_MELS + 2];

static arm_rfft_fast_instance_f32 fft_instance;

static float hz_to_mel(float hz)
{
    return 2595.0f * log10f(1.0f + hz / 700.0f);
}

static float mel_to_hz(float mel)
{
    return 700.0f * (powf(10.0f, mel / 2595.0f) - 1.0f);
}

static void build_mel_bin_points(void)
{
    float mel_min = hz_to_mel(0.0f);
    float mel_max = hz_to_mel((float)SAMPLE_RATE / 2.0f);

    for (int i = 0; i < N_MELS + 2; i++)
    {
        float mel = mel_min + ((mel_max - mel_min) * (float)i) / (float)(N_MELS + 1);
        float hz = mel_to_hz(mel);
        int bin = (int)floorf(((float)(N_FFT + 1) * hz) / (float)SAMPLE_RATE);

        if (bin < 0) bin = 0;
        if (bin > N_FFT / 2) bin = N_FFT / 2;

        mel_bin_points[i] = bin;
    }
}

static void build_dct_matrix(void)
{
    for (int k = 0; k < N_MFCC; k++)
    {
        for (int m = 0; m < N_MELS; m++)
        {
            dct_matrix[k][m] = cosf((MFCC_PI * (float)k * ((float)m + 0.5f)) / (float)N_MELS);
        }
    }
}

void MFCC_Init(void)
{
    for (int i = 0; i < FRAME_LEN; i++)
    {
        hamming_window[i] = 0.54f - 0.46f * cosf((2.0f * MFCC_PI * (float)i) / (float)(FRAME_LEN - 1));
    }

    arm_status status = arm_rfft_fast_init_f32(&fft_instance, N_FFT);
    if (status != ARM_MATH_SUCCESS)
    {
        while (1)
        {
            /* FFT init failed */
        }
    }

    build_mel_bin_points();
    build_dct_matrix();
}

void MFCC_ExtractFloat(const int16_t *pcm_input_1s, float *mfcc_output)
{
    for (int i = 0; i < MFCC_FEATURE_LEN; i++)
    {
        mfcc_output[i] = 0.0f;
    }

    for (int frame = 0; frame < NUM_FRAMES; frame++)
    {
        int start_index = frame * FRAME_STEP;

        /* 1. Pre-emphasis + Hamming window */
        for (int n = 0; n < FRAME_LEN; n++)
        {
            float current = (float)pcm_input_1s[start_index + n];
            float emphasized;

            if (n == 0)
            {
                emphasized = current;
            }
            else
            {
                float previous = (float)pcm_input_1s[start_index + n - 1];
                emphasized = current - PRE_EMPHASIS * previous;
            }

            frame_buffer[n] = emphasized * hamming_window[n];
        }

        /* 2. Zero padding */
        for (int n = FRAME_LEN; n < N_FFT; n++)
        {
            frame_buffer[n] = 0.0f;
        }

        /* 3. FFT */
        arm_rfft_fast_f32(&fft_instance, frame_buffer, fft_output, 0);

        /* 4. Power spectrum */
        power_spectrum[0] = fft_output[0] * fft_output[0];

        for (int k = 1; k < N_FFT / 2; k++)
        {
            float real = fft_output[2 * k];
            float imag = fft_output[2 * k + 1];
            power_spectrum[k] = real * real + imag * imag;
        }

        power_spectrum[N_FFT / 2] = fft_output[1] * fft_output[1];

        /* 5. Mel filterbank + log, computed without storing full 40x513 filterbank in RAM */
        for (int m = 0; m < N_MELS; m++)
        {
            int left = mel_bin_points[m];
            int center = mel_bin_points[m + 1];
            int right = mel_bin_points[m + 2];

            if (center == left) center = left + 1;
            if (right == center) right = center + 1;
            if (right > N_FFT / 2) right = N_FFT / 2;

            float sum = 0.0f;

            for (int k = left; k < center; k++)
            {
                if (k >= 0 && k <= N_FFT / 2)
                {
                    float weight = (float)(k - left) / (float)(center - left);
                    sum += power_spectrum[k] * weight;
                }
            }

            for (int k = center; k < right; k++)
            {
                if (k >= 0 && k <= N_FFT / 2)
                {
                    float weight = (float)(right - k) / (float)(right - center);
                    sum += power_spectrum[k] * weight;
                }
            }

            mel_energy[m] = logf(sum + EPSILON);
        }

        /* 6. DCT: log Mel energy -> MFCC */
        for (int k = 0; k < N_MFCC; k++)
        {
            float coeff = 0.0f;

            for (int m = 0; m < N_MELS; m++)
            {
                coeff += mel_energy[m] * dct_matrix[k][m];
            }

            mfcc_output[frame * N_MFCC + k] = coeff;
        }
    }
}

void MFCC_ExtractFloat2s(const int16_t *pcm_input_2s, float *mfcc_output_2s)
{
    for (int w = 0; w < KWS_NUM_WINDOWS; w++)
    {
        const int16_t *window_pcm = &pcm_input_2s[w * KWS_WINDOW_STEP];
        float *window_mfcc = &mfcc_output_2s[w * MFCC_FEATURE_LEN];
        MFCC_ExtractFloat(window_pcm, window_mfcc);
    }
}

void MFCC_Quantize(const float *mfcc_float,
                   int8_t *mfcc_int8,
                   uint32_t feature_len,
                   float scale,
                   int zero_point)
{
    for (uint32_t i = 0; i < feature_len; i++)
    {
        int32_t q = (int32_t)roundf(mfcc_float[i] / scale + (float)zero_point);

        if (q > 127) q = 127;
        else if (q < -128) q = -128;

        mfcc_int8[i] = (int8_t)q;
    }
}
