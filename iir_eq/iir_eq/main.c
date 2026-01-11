// 文件编码修正建议：请将此文件保存为 UTF-8 无 BOM 或 UTF-16 编码。
// 这样可以避免 C4819 编码警告，并确保中文注释不会丢失。
// Visual Studio 中操作：文件 -> 另存为 -> 选择编码 -> 选择 UTF-8 无 BOM 或 UTF-16。

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define NUM_BANDS 15
#define PI 3.14159265358979323846
#define DEFAULT_Q 1.0  // 默认Q值，用户不再需要关注此项

int sample_rate = 44100;
int band_index[15] = { 0,1,2,3,4,5,6,7,8,9,10,11,12,13,14 };
double center_freq[15] = { 25.0f, 40.0f, 63.0f, 100.0f, 160.0f,
                            250.0f, 400.0f, 630.0f, 1000.0f, 1600.0f,
                            2500.0f, 4000.0f, 6300.0f, 10000.0f, 16000.0f };
// 修改：增益数组改为按dB单位
double gain_db[15] = {
                    -6.02, -6.02, 6.02,  // 6.02 dB = 2倍线性增益
                    6.02, 6.02, 6.02,
                    6.02, 6.02, 6.02,
                    6.02, 6.02, 6.02,
                    6.02, 6.02, 6.02 };
// 删除带宽数组，不再需要用户设置

// 修改：只显示增益dbGain
typedef struct {
    double b0, b1, b2;  // 前向系数
    double a1, a2;      // 反馈系数
    double x1, x2;      // 输入延迟
    double y_1, y_2;    // 输出延迟（重命名以避免与系统符号冲突）
} BiquadFilter;

// 修改：简化EQ结构，只保留与增益相关的参数
typedef struct {
    BiquadFilter filters[NUM_BANDS];
    double center_freqs[NUM_BANDS];
    double gain_db[NUM_BANDS];  // 增益单位为dB
    double sample_rate;
} BandpassEQ;

// 修改：根据增益自动计算alpha
double calculate_alpha_from_gain(double gain_db) {
    // 根据增益自动确定alpha值
    double gain_linear = pow(10.0, gain_db / 20.0);

    // 当增益为0dB时，alpha = sin(w0) / (2 * DEFAULT_Q)
    // 当增益较大时，适当调整以保持良好频率响应
    if (gain_db == 0.0) {
        return 1.0 / (2 * DEFAULT_Q);
    }
    else {
        // 非线性调整，确保滤波器稳定性
        return 1.0 / (2 * DEFAULT_Q) * (1.0 + fabs(gain_db / 40.0));
    }
}

// 修改：简化参数，只使用中心频率和增益
void calculate_biquad_coeff(BiquadFilter* filter, double freq, double gain_db, double sample_rate) {
    // 将Hz转换为归一化频率
    double w0 = 2.0 * PI * freq / sample_rate;
    double cos_w0 = cos(w0);
    double sin_w0 = sin(w0);

    // 计算增益参数（线性单位）
    double gain_linear = pow(10.0, gain_db / 20.0);

    // 根据增益自动计算alpha
    double alpha = calculate_alpha_from_gain(gain_db);

    // 计算系数
    double b0 = alpha * gain_linear;
    double b1 = 0.0;
    double b2 = -alpha * gain_linear;
    double a0 = 1.0 + alpha / gain_linear;
    double a1 = -2.0 * cos_w0;
    double a2 = 1.0 - alpha / gain_linear;

    // 归一化系数
    filter->b0 = b0 / a0;
    filter->b1 = b1 / a0;
    filter->b2 = b2 / a0;
    filter->a1 = a1 / a0;
    filter->a2 = a2 / a0;
}

// 修改：初始化函数只需要增益db参数
BandpassEQ* init_bandpass_eq(double sample_rate) {
    BandpassEQ* eq = (BandpassEQ*)malloc(sizeof(BandpassEQ));
    if (!eq) return NULL;

    eq->sample_rate = sample_rate;

    // 设置中心频率（对数间隔分布）
    double start_freq = 20.0;   // 起始频率20Hz
    double end_freq = 20000.0;  // 结束频率20kHz

    for (int i = 0; i < NUM_BANDS; i++) {
        // 对数间隔分布
        eq->center_freqs[i] = start_freq * pow(end_freq / start_freq, (double)i / (NUM_BANDS - 1));
        eq->gain_db[i] = 0.0;     // 默认增益为0dB（无增益）

        // 初始化滤波器延迟线
        eq->filters[i].x1 = 0.0;
        eq->filters[i].x2 = 0.0;
        eq->filters[i].y_1 = 0.0;
        eq->filters[i].y_2 = 0.0;

        // 计算滤波器系数（只使用中心和增益参数）
        calculate_biquad_coeff(&eq->filters[i], eq->center_freqs[i], eq->gain_db[i], sample_rate);
    }

    return eq;
}

// 修改：用户只需要设置增益（dB）
void set_band_gain(BandpassEQ* eq, int band_index, double gain_db) {
    if (band_index < 0 || band_index >= NUM_BANDS) return;

    eq->gain_db[band_index] = gain_db;

    // 重新计算滤波器系数
    calculate_biquad_coeff(&eq->filters[band_index], eq->center_freqs[band_index], gain_db, eq->sample_rate);
}

// 处理单个样本（保持不变）
double process_sample(BandpassEQ* eq, double input) {
    double output = input;

    for (int i = 0; i < NUM_BANDS; i++) {
        BiquadFilter* filter = &eq->filters[i];

        // 差分方程计算
        double result = filter->b0 * output + filter->b1 * filter->x1 + filter->b2 * filter->x2
            - filter->a1 * filter->y_1 - filter->a2 * filter->y_2;

        // 更新延迟线
        filter->x2 = filter->x1;
        filter->x1 = output;
        filter->y_2 = filter->y_1;
        filter->y_1 = result;

        output = result;
    }

    return output;
}

// 处理音频缓冲区（保持不变）
void process_buffer(BandpassEQ* eq, double* input, double* output, int length) {
    for (int i = 0; i < length; i++) {
        output[i] = process_sample(eq, input[i]);
    }
}

// 重置滤波器状态（保持不变）
void reset_filters(BandpassEQ* eq) {
    for (int i = 0; i < NUM_BANDS; i++) {
        eq->filters[i].x1 = 0.0;
        eq->filters[i].x2 = 0.0;
        eq->filters[i].y_1 = 0.0;
        eq->filters[i].y_2 = 0.0;
    }
}

// 释放内存（保持不变）
void free_bandpass_eq(BandpassEQ* eq) {
    if (eq) {
        free(eq);
    }
}

// 修改：打印参数时只显示db增益
void print_eq_params(BandpassEQ* eq) {
    printf("15-band equalizer parameters (db gain only):\n");
    printf("sample rate: %.1f Hz\n", eq->sample_rate);
    printf("Q value is fixed to %.1f (auto adjusted)\n", DEFAULT_Q);
    printf("band\tcenter freq(Hz)\tgain(dB)\tb0\t\tb1\t\tb2\n");
    printf("------\t---------------\t--------\t-----\t\t-----\t\t-----\n");
    for (int i = 0; i < NUM_BANDS; i++) {
        printf("%d\t%.1f\t\t%+.1f dB\t\t%.4f\t\t%.4f\t\t%.4f\n",
            i + 1, eq->center_freqs[i], eq->gain_db[i],
            eq->filters[i].b0, eq->filters[i].b1, eq->filters[i].b2);
    }
    printf("\n");
}

// 读取PCM文件（保持不变）
double* read_pcm_file(const char* filename, int* sample_count, int sample_rate) {
    FILE* file = fopen(filename, "rb");
    if (!file) {
        printf("can't open pcm file: %s\n", filename);
        return NULL;
    }

    fseek(file, 0, SEEK_END);
    long file_size = ftell(file);
    fseek(file, 0, SEEK_SET);

    *sample_count = file_size / sizeof(short);

    double* samples = (double*)malloc(*sample_count * sizeof(double));
    if (!samples) {
        fclose(file);
        return NULL;
    }

    short* temp_buffer = (short*)malloc(file_size);
    if (fread(temp_buffer, 1, file_size, file) != file_size) {
        printf("failed to read pcm\n");
        free(temp_buffer);
        free(samples);
        fclose(file);
        return NULL;
    }

    for (int i = 0; i < *sample_count; i++) {
        samples[i] = (double)temp_buffer[i] / 32768.0;
    }

    free(temp_buffer);
    fclose(file);
    return samples;
}

// 写入PCM文件（保持不变）
int write_pcm_file(const char* filename, double* samples, int sample_count) {
    FILE* file = fopen(filename, "wb");
    if (!file) {
        printf("无法创建PCM文件: %s\n", filename);
        return -1;
    }

    short* temp_buffer = (short*)malloc(sample_count * sizeof(short));
    for (int i = 0; i < sample_count; i++) {
        double sample = samples[i];
        if (sample > 1.0) sample = 1.0;
        if (sample < -1.0) sample = -1.0;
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

int main(int argc, char* argv[]) {
    const char* input_filename = "D:\\codeql-home\\iir_eq\\iir_eq\\sweep.pcm";
    const char* output_filename = "D:\\codeql-home\\iir_eq\\iir_eq\\sweep_out.pcm";

    printf("read pcm file: %s\n", input_filename);

    // 读取PCM文件
    int sample_count;
    double* input_samples = read_pcm_file(input_filename, &sample_count, sample_rate);
    if (!input_samples) {
        printf("read pcm file failed\n");
        return 1;
    }

    printf("total %d samples has been read\n", sample_count);

    // 初始化均衡器
    BandpassEQ* eq = init_bandpass_eq((double)sample_rate);
    if (!eq) {
        printf("failed to initialize equalizer\n");
        free(input_samples);
        return 1;
    }

    // 修改：用户只需要设置增益（单位dB）
    printf("\nSetting equalizer gains (db only):\n");
    for (int i = 0; i < NUM_BANDS; i++) {
        // 从gain_db数组读取dB值
        set_band_gain(eq, band_index[i], gain_db[i]);
        printf("Band %d: center freq: %.1fHz, gain: %+.1f dB\n",
            band_index[i], center_freq[i], gain_db[i]);
    }

    print_eq_params(eq);

    // 分配输出数据内存
    double* output_samples = (double*)malloc(sample_count * sizeof(double));
    if (!output_samples) {
        printf("allocate memory failed\n");
        free_bandpass_eq(eq);
        free(input_samples);
        return 1;
    }

    // 处理音频数据
    printf("start to process data...\n");
    process_buffer(eq, input_samples, output_samples, sample_count);
    printf("process done\n");

    // 写入输出PCM文件
    if (write_pcm_file(output_filename, output_samples, sample_count) != 0) {
        printf("failed to write pcm file\n");
        free(output_samples);
        free_bandpass_eq(eq);
        free(input_samples);
        return 1;
    }

    printf("the output data saved to file: %s\n", output_filename);

    // 清理内存
    free(input_samples);
    free(output_samples);
    free_bandpass_eq(eq);

    return 0;
}
