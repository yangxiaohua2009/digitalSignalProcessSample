#pragma once

#define NUM_BANDS 15
#define PI 3.14159265358979323846
#define DEFAULT_Q 2.0

#ifndef DUALDRC_EPS
#define DUALDRC_EPS 1e-12f
#endif

// 滤波器系数结构
typedef struct {
    float b0, b1, b2;
    float a1, a2;
    float x1, x2, y_1, y_2;
} BiquadFilter;

// 均衡器结构
typedef struct {
    BiquadFilter filters[NUM_BANDS];
    float center_freqs[NUM_BANDS];
    float gain_db[NUM_BANDS];
    float compensation_gain[NUM_BANDS];
    float sample_rate;
} BandpassEQ;

// 双阈值动态范围压缩器结构
typedef struct {
    // 用户可调参数
    float sampleRate;          // 采样率
    float threshLowDb;         // 低阈值（dB）
    float threshHighDb;        // 高阈值（dB）
    float ratioExp;            // 扩展比率（>1.0）
    float ratioComp;           // 压缩比率（>=1.0）
    float ratioNoise;
    float makeupDb;            // 补偿增益（dB）

    // Alpha滤波器参数
    float alphaRms;            // RMS检测器的alpha系数
    float alphaGain_release;  // 增益平滑的alpha系数
    float alphaGain_attack;
    float alphaAutoGainLimiter;
    // 内部状态
    float envRmsEmergyMax;         // Alpha滤波后的RMS包络
    float envRmsEmergy;       // 能量检测的RMS包络
    int envRmsWinSize;
    int envRmsWinCnt;
    float gainSmoothed;       // 平滑增益
    float gainAutoLimiter;    // 自动增益限制器输出增益
    float gainLimiter; // 当前计算的增益（dB）
} DualThresholdCompressor;




