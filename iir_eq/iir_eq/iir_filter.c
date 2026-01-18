#pragma warning(disable : 4819)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "myprivate.h"



float* env_output;// = (float*)malloc(sample_count * sizeof(float));
float* smoothdgain_output;// = (float*)malloc(sample_count * sizeof(float));

int sample_rate = 48000;
int band_index[15] = { 0,1,2,3,4,5,6,7,8,9,10,11,12,13,14 };
float center_freq[15] = {
    25.0f, 40.0f, 63.0f, 100.0f, 160.0f,
    250.0f, 400.0f, 630.0f, 1000.0f, 1600.0f,
    2500.0f, 4000.0f, 6300.0f, 10000.0f, 16000.0f
};
float gain_db[15] = {
    -12.0f, -12.0f, -12.0f,
    -0.0f, -0.0f, -0.0f,
    -0.0f, -2.0f, -1.0f,
    -2.0f, -4.0f, -12.0f,
    -12.0f, -12.0f, -0.0f
};
//extern float* read_pcm_file(const char* filename, int* sample_count, int sample_rate);
//extern int write_pcm_file(const char* filename, float* samples, int sample_count);
extern DualThresholdCompressor* init_dual_threshold_compressor(int sample_rate);
extern void set_dual_threshold_params(
    DualThresholdCompressor* d,
    float threshLowDb,
    float threshHighDb,
    float ratioExp,
    float ratioComp,
    float ratioNoise,
    float alphaRms,            // RMS检测器的alpha系数
    float alphaGain_release,  // 增益平滑的alpha系数
    float alphaGain_attack,
    float alphaAutoGainLimiter,
    int envRmsWinSize,
    float makeupDb,
    float gainLimiter
);
extern void free_dual_threshold_compressor(DualThresholdCompressor* d);
extern void DualDRC_ProcessBuffer(DualThresholdCompressor* d, float* input, float* output, int length);

// 读取PCM文件
float* read_pcm_file(const char* filename, int* sample_count, int sample_rate) {
    FILE* file;
    fopen_s(&file, filename, "rb");
    if (!file) {
        printf("can't open pcm file: %s\n", filename);
        return NULL;
    }
    fseek(file, 0, SEEK_END);
    long file_size = ftell(file);
    fseek(file, 0, SEEK_SET);
    *sample_count = file_size / sizeof(short);
    float* samples = (float*)malloc(*sample_count * sizeof(float));
    if (!samples) {
        fclose(file);
        return NULL;
    }
    short* temp_buffer = (short*)malloc(file_size);
    if (!temp_buffer || fread(temp_buffer, 1, file_size, file) != file_size) {
        printf("failed to read pcm\n");
        free(temp_buffer);
        free(samples);
        fclose(file);
        return NULL;
    }
    for (int i = 0; i < *sample_count; i++) {
        //printf("read pcm, data = %d\n", temp_buffer[i]);
        samples[i] = (float)((float)temp_buffer[i] / (float)32768.0);
        //printf("convert pcm, data = %.4f\n", samples[i]);
    }
    free(temp_buffer);
    fclose(file);
    return samples;
}

// 写入PCM文件
int write_pcm_file(const char* filename, float* samples, int sample_count) {
    FILE* file;
    fopen_s(&file, filename, "wb");
    if (!file) {
        printf("无法创建PCM文件: %s\n", filename);
        return -1;
    }
    short* temp_buffer = (short*)malloc(sample_count * sizeof(short));
    for (int i = 0; i < sample_count; i++) {
        double sample = fmax(fmin(samples[i], 1.0), -1.0);
        temp_buffer[i] = (short)(sample * 32767.0);
    }
    if (fwrite(temp_buffer, sizeof(short), sample_count, file) != sample_count) {
        printf("failed to write pcm\n");
        free(temp_buffer);
        fclose(file);
        return -1;
    }
    free(temp_buffer);
    fclose(file);
    return 0;
}




// 计算IIR滤波器系数
void calculate_biquad_coeff(BiquadFilter* filter, float freq, float gain_db, float sample_rate) {
    float w0 = 2.0f * (float)PI * freq / sample_rate;
    float cos_w0 = (float)cos((double)w0);
    float sin_w0 = (float)sin((double)w0);
    float gain_linear = (float)pow((double)10.0f, (double)gain_db / (double)40.0f);
    float alpha = sin_w0 / (2.0f * (float)DEFAULT_Q);
    float b0 = 1+alpha* gain_linear;
    float b1 = -2* cos_w0;
    float b2 = 1-alpha * gain_linear;
    float a0 = 1.0f + alpha/ gain_linear;
    float a1 = -2.0f * cos_w0;
    float a2 = 1.0f - alpha/ gain_linear;
    filter->b0 = b0 / a0;
    filter->b1 = b1 / a0;
    filter->b2 = b2 / a0 ;
    filter->a1 = a1 / a0;
    filter->a2 = a2 / a0;
}

// 计算均衡器补偿增益
void calculate_compensation_gain(BandpassEQ* eq) {
    for (int i = 0; i < NUM_BANDS; i++) {
        eq->compensation_gain[i] = -eq->gain_db[i];
    }
}

// 初始化均衡器
BandpassEQ* init_bandpass_eq(int sample_rate) {
    BandpassEQ* eq = (BandpassEQ*)malloc(sizeof(BandpassEQ));
    if (!eq) return NULL;
    eq->sample_rate = (float)sample_rate;
    float start_freq = 20.0;
    float end_freq = 20000.0;
    for (int i = 0; i < NUM_BANDS; i++) {
        eq->center_freqs[i] = start_freq * (float)pow((double)(end_freq / start_freq), (double)i / (NUM_BANDS - 1));
        eq->gain_db[i] = 0.0;
        eq->filters[i].x1 = eq->filters[i].x2 = 0.0;
        eq->filters[i].y_1 = eq->filters[i].y_2 = 0.0;
        calculate_biquad_coeff(&eq->filters[i], eq->center_freqs[i], eq->gain_db[i], (float)sample_rate);
    }
    return eq;
}

// 设置频段增益
void set_band_gain(BandpassEQ* eq, int band_index, float gain_db, float freq) {
    if (band_index < 0 || band_index >= NUM_BANDS) return;
    eq->gain_db[band_index] = gain_db;
    eq->center_freqs[band_index] = freq;
    calculate_biquad_coeff(&eq->filters[band_index], eq->center_freqs[band_index], gain_db, eq->sample_rate);
}

// 处理单个EQ样本
float process_eq_sample(BandpassEQ* eq, float input) {
    float total_output = input;
    for (int i = 0; i < NUM_BANDS; i++) {
        BiquadFilter* filter = &eq->filters[i];
		double gain_db = eq->gain_db[i];
        if (gain_db == 0) {
			continue;
        }
        float result = filter->b0 * total_output + filter->b1 * filter->x1 + filter->b2 * filter->x2
            - filter->a1 * filter->y_1 - filter->a2 * filter->y_2;
        filter->x2 = filter->x1;
        filter->x1 = total_output;
        filter->y_2 = filter->y_1;
        filter->y_1 = result;
        total_output = result;

    }
    return total_output; // 两倍增益补偿
}

// 处理EQ缓冲区
void process_eq_buffer(BandpassEQ* eq, float* input, float* output, int length) {
    for (int i = 0; i < length; i++) {
        //printf("process_eq_buffer, input data : %.4f\n", input[i]);
        output[i] = process_eq_sample(eq, input[i]);
        //printf("process_eq_buffer, output data : %.4f\n", output[i]);
    }
}

// 重置EQ滤波器状态
void reset_eq_filters(BandpassEQ* eq) {
    for (int i = 0; i < NUM_BANDS; i++) {
        eq->filters[i].x1 = eq->filters[i].x2 = 0.0;
        eq->filters[i].y_1 = eq->filters[i].y_2 = 0.0;
    }
}

// 释放EQ内存
void free_bandpass_eq(BandpassEQ* eq) {
    free(eq);
}

// 打印EQ参数
void print_eq_params(BandpassEQ* eq) {
    printf("15-band equalizer parameters (db gain only):\n");
    printf("sample rate: %.1f Hz\nQ value is fixed to %.1f (auto adjusted)\n", eq->sample_rate, DEFAULT_Q);
    printf("band\tcenter freq(Hz)\tgain(dB)\tb0\t\tb1\t\tb2\n");
    printf("------\t---------------\t--------\t-----\t\t-----\t\t-----\n");
    for (int i = 0; i < NUM_BANDS; i++) {
        printf("%d\t%.1f\t\t%+.1f dB\t\t%.4f\t%.4f\t%.4f\n",
            i + 1, eq->center_freqs[i], eq->gain_db[i],
            eq->filters[i].b0, eq->filters[i].b1, eq->filters[i].b2);
    }
}


// 主函数
int main(int argc, char* argv[]) {
    const char* input_filename = "D:\\codeql-home\\DigitalSignalPorcess\\iir_eq\\iir_eq\\voice.pcm";
    const char* drc_output_filename = "D:\\codeql-home\\DigitalSignalPorcess\\iir_eq\\iir_eq\\sweep_1v_drc_out.pcm";
    const char* eq_output_filename = "D:\\codeql-home\\DigitalSignalPorcess\\iir_eq\\iir_eq\\sweep_1v_eq_out.pcm";
    const char* env_filename = "D:\\codeql-home\\DigitalSignalPorcess\\iir_eq\\iir_eq\\sweep_1v_env_out.pcm";
    const char* smoothedgain_filename = "D:\\codeql-home\\DigitalSignalPorcess\\iir_eq\\iir_eq\\sweep_1v_smoothedgain_out.pcm";


    //const char* input_filename = "D:\\codeql-home\\Driver\\digital_signal_process\\iir_drc_sample\\tonesweep.pcm";
    //const char* drc_output_filename = "D:\\codeql-home\\Driver\\digital_signal_process\\iir_drc_sample\\sweep_drc_out.pcm";
    //const char* eq_output_filename = "D:\\codeql-home\\Driver\\digital_signal_process\\iir_drc_sample\\sweep_eq_out.pcm";

    printf("read pcm file: %s\n", input_filename);
    int sample_count;
    float* input_samples = read_pcm_file(input_filename, &sample_count, (int)sample_rate);
    if (!input_samples) {
        printf("read pcm file failed\n");
        return 1;
    }
    printf("total %d samples has been read\n", sample_count);
    BandpassEQ* eq = init_bandpass_eq(sample_rate);
    if (!eq) {
        printf("failed to initialize equalizer\n");
        free(input_samples);
        return 1;
    }
    printf("\nSetting equalizer gains:\n");
    for (int i = 0; i < NUM_BANDS; i++) {
        set_band_gain(eq, band_index[i], gain_db[i], center_freq[i]);
        printf("  Band %d: %.1fHz, gain: %+.1f dB\n", i + 1, center_freq[i], gain_db[i]);
    }
    calculate_compensation_gain(eq);
    print_eq_params(eq);
    DualThresholdCompressor* compressor = init_dual_threshold_compressor((int)sample_rate);
    if (!compressor) {
        printf("failed to initialize compressor\n");
        free_bandpass_eq(eq);
        free(input_samples);
        return 1;
    }
    if(eq->gain_db[0] == 0.0f && eq->gain_db[1] == 0.0f && eq->gain_db[2] == 0.0f &&
       eq->gain_db[3] == 0.0f && eq->gain_db[4] == 0.0f && eq->gain_db[5] == 0.0f &&
       eq->gain_db[6] == 0.0f && eq->gain_db[7] == 0.0f && eq->gain_db[8] == 0.0f &&
       eq->gain_db[9] == 0.0f && eq->gain_db[10] == 0.0f && eq->gain_db[11] == 0.0f &&
       eq->gain_db[12] == 0.0f && eq->gain_db[13] == 0.0f && eq->gain_db[14] == 0.0f ) {
        printf("Warning: All EQ band gains are set to 0 dB, EQ processing will have no effect.\n");
        set_dual_threshold_params(compressor, -80.0f, -6.0f, 1.5f, 1.5f, 2.0f, 0.05f, 0.2f, 0.05f, 0.05f, 1000, 0.0f, -0.25f);
	}
    else {
        set_dual_threshold_params(compressor, -80.0f, -6.0f, 1.5f, 2.0f, 2.0f, 0.05f, 0.2f, 0.05f, 0.05f, 1000, 1.25f, -0.25f);
    }
    float* eq_output = (float*)malloc(sample_count * sizeof(float));
    float* final_output = (float*)malloc(sample_count * sizeof(float));

    env_output = (float*)malloc(sample_count * sizeof(float));
    smoothdgain_output = (float*)malloc(sample_count * sizeof(float));
    if (!eq_output || !final_output || !env_output || !smoothdgain_output) {
        printf("allocate memory failed\n");
        if (compressor) free(compressor);
        free_bandpass_eq(eq);
        free(input_samples);
		if (eq_output) free(eq_output);
		if (final_output) free(final_output);
		if (env_output) free(env_output);
		if (smoothdgain_output) free(smoothdgain_output);
        return 1;
    }
    printf("\nProcessing audio: EQ -> Compressor\n");
    process_eq_buffer(eq, input_samples, eq_output, sample_count);
    if(write_pcm_file(eq_output_filename, eq_output, sample_count) !=0) {
        printf("failed to write pcm file\n");
        free(final_output);
        free(eq_output);
        free_dual_threshold_compressor(compressor);
        free_bandpass_eq(eq);
        free(input_samples);
        free(env_output);
        free(smoothdgain_output);
        return 1;
	}
    printf("processed audio saved to: %s\n", eq_output_filename);
    DualDRC_ProcessBuffer(compressor, eq_output, final_output, sample_count);
    if (write_pcm_file(drc_output_filename, final_output, sample_count) != 0) {
        printf("failed to write pcm file\n");
        free(final_output);
        free(eq_output);
        free_dual_threshold_compressor(compressor);
        free_bandpass_eq(eq);
        free(input_samples);
        free(env_output);
        free(smoothdgain_output);
        return 1;
    }

    if (write_pcm_file(env_filename, env_output, sample_count) != 0) {
        printf("failed to write pcm file\n");
        free(final_output);
        free(eq_output);
        free_dual_threshold_compressor(compressor);
        free_bandpass_eq(eq);
        free(input_samples);
        free(env_output);
        free(smoothdgain_output);
        return 1;
    }
    if (write_pcm_file(smoothedgain_filename, smoothdgain_output, sample_count) != 0) {
        printf("failed to write pcm file\n");
        free(final_output);
        free(eq_output);
        free_dual_threshold_compressor(compressor);
        free_bandpass_eq(eq);
        free(input_samples);
        free(env_output);
        free(smoothdgain_output);
        return 1;
    }

    printf("processed audio saved to: %s\n", drc_output_filename);
    free(input_samples);
    free(eq_output);
    free(final_output);
    free(env_output);
    free(smoothdgain_output);
    free_dual_threshold_compressor(compressor);
    free_bandpass_eq(eq);
    return 0;
}
