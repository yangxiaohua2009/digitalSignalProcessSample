#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "myprivate.h"

extern float* env_output;// = (float*)malloc(sample_count * sizeof(float));
extern float* smoothdgain_output;// = (float*)malloc(sample_count * sizeof(float));
int samplerate = 48000;

// 初始化双阈值动态范围压缩器
DualThresholdCompressor* init_dual_threshold_compressor(int sample_rate) {
    DualThresholdCompressor* d = (DualThresholdCompressor*)malloc(sizeof(DualThresholdCompressor));
    if (!d) return NULL;

    d->sampleRate = (sample_rate > 0.0f) ? (float)sample_rate : 48000.0f;

    // 默认参数设置
    d->threshLowDb = -80.0f;    // 低阈值
    d->threshHighDb = -6.0f;    // 高阈值
    d->ratioExp = 1.5f;         // 扩展比率
    d->ratioComp = 4.0f;        // 压缩比率
    d->ratioNoise = 2;      // 噪声门比率
    d->makeupDb = 0.0f;         // 补偿增益

    // Alpha滤波器参数
    d->alphaGain_attack = 0.050f;      // 增益平滑alpha
    d->alphaGain_release = 0.2f;       // 增益平滑alpha
    d->alphaRms = 0.2f;
    d->alphaAutoGainLimiter = 0.2f;

    // 状态初始化
    d->envRmsEmergyMax = DUALDRC_EPS;
    d->envRmsEmergy = DUALDRC_EPS;
    d->envRmsWinSize = 4800;
    d->envRmsWinCnt = 0;
    d->gainSmoothed = 0.0f;
    d->gainAutoLimiter = 0.0f;
    d->gainLimiter = 0.0f;

    return d;
}

/* 工具 */
static inline float db_to_lin(float db) { return powf(10.0f, db * 0.05f); }
static inline float lin_to_db(float lin) { return 20.0f * log10f(fmaxf(lin, DUALDRC_EPS)); }
static inline float exp_coef_ms(float ms, float fs)
{
    float tau = fmaxf(ms * 0.001f, 1e-6f);
    return expf(-1.0f / (tau * fs));
}
//音频数据取绝对值
static inline float Get_AbsV(float in)
{
    return (in >= 0) ? in : in * -1.0f;
}

// 设置双阈值压缩器参数
void set_dual_threshold_params(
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
) {
    if (!d) return;
    // 确保阈值顺序正确    
    if (threshLowDb > threshHighDb) {
        float tmp = threshLowDb;
        threshLowDb = threshHighDb;
        threshHighDb = tmp;
    }
    d->threshLowDb = threshLowDb;
    d->threshHighDb = threshHighDb;
    d->ratioExp = (ratioExp > 1.0f) ? ratioExp : 1.0f;
    d->ratioComp = (ratioComp >= 1.0f) ? ratioComp : 1.0f;
    d->ratioNoise = (ratioNoise >= 1.0f) ? ratioNoise : 1.0f;
    d->makeupDb = makeupDb;
    // 设置Alpha滤波器参数    
    d->alphaRms = (float)exp(-1.0 / (alphaRms * d->sampleRate));//fmaxf(0.001f, fminf(0.999f, alphaRms));
    d->alphaGain_attack = (float)exp(-1.0 / (alphaGain_attack * d->sampleRate));//fmaxf(0.001f, fminf(0.999f, alphaGain_release));
    d->alphaGain_release = (float)exp(-1.0 / (alphaGain_release * d->sampleRate));
    d->alphaAutoGainLimiter = (float)exp(-1.0 / (alphaAutoGainLimiter * d->sampleRate)); //fmaxf(0.001f, fminf(0.999f, alphaAutoGainLimiter));
    d->envRmsWinSize = (envRmsWinSize > 0) ? envRmsWinSize : 4800;
    d->gainLimiter = (gainLimiter > 0) ? 0.0f : gainLimiter;
}

//获取音频数据符号，负数为-1，正数为1
float DualDRC_GetSign(float in)
{
    if (in >= 0.0f)
        return 1.0f;
    else
        return -1.0f;
}
//计算RMS能量包络，使用加时间窗的最大值检测和Alpha滤波
void  DualDRC_CalEmergy(DualThresholdCompressor* d, float absin)
{
    if (absin >= d->envRmsEmergyMax)
        d->envRmsEmergyMax = absin;
    else {
        d->envRmsWinCnt++;
        if (d->envRmsWinCnt >= d->envRmsWinSize) {
            d->envRmsEmergyMax = absin;
            d->envRmsWinCnt = 0;
        }
        d->envRmsEmergy = d->alphaRms * d->envRmsEmergy + (1.0f - d->alphaRms) * d->envRmsEmergyMax;


    }
}

/*
* Hard Knee 双阈值动态范围压缩器增益计算
* 支持两个阈值：低阈值和高阈值，
*       当信号超过高阈值时进行压缩
*       当信号低于低阈值时进行加速衰减信号幅值
* 	    当信号在两个阈值之间时扩展
* 输出每一段对应的增益值，以db形式表示
*/
float  gain_computer_db(
    DualThresholdCompressor* d,
    float s_db
)
{
    if (s_db > d->threshHighDb) {
        return (s_db - d->threshHighDb) / d->ratioComp + d->threshHighDb - s_db;
    }
    else if (s_db > d->threshLowDb) {
        return	(s_db - d->threshHighDb) / d->ratioExp + d->threshHighDb - s_db;
    }
    else {
        return (s_db - d->threshLowDb) * d->ratioNoise + d->threshLowDb - s_db;
    }
}

void Smooth_Gain(DualThresholdCompressor* d, float gain)
{
    if (gain > d->gainSmoothed)
        d->gainSmoothed = d->gainSmoothed * d->alphaGain_attack + gain * (1.0f - d->alphaGain_attack);
    else
        d->gainSmoothed = d->gainSmoothed * d->alphaGain_release + gain * (1.0f - d->alphaGain_release);


}



// 软限幅器实现
void AutoGainLimiter(DualThresholdCompressor* d, float s_db) {
    float s_gain_makeup_db = 0.0f;
    //while (1) {
        s_gain_makeup_db = d->gainSmoothed + d->makeupDb;
        if ((s_gain_makeup_db + s_db) > 0) {
            d->gainSmoothed = d->gainLimiter - s_db;
            d->gainAutoLimiter = d->alphaAutoGainLimiter * d->gainAutoLimiter + (1 - d->alphaAutoGainLimiter) * d->gainSmoothed;
        }
        else {
            d->gainAutoLimiter = s_gain_makeup_db + d->gainLimiter;
            //break;
        }
    //}
}

float soft_limiter(float in)
{
    if (in > 0.999f)
        return 0.999f;
    else if (in < -0.999f)
        return -0.999f;
    else
        return in;
}

/* 处理单个样本 */
float DualDRC_ProcessSample(DualThresholdCompressor* d, float in)
{
    if (!d) return in;
    float sign = DualDRC_GetSign(in);
    //printf("DualDRC_ProcessSample,sign : %.4f\n", sign);
    float absin = Get_AbsV(in);
    //printf("DualDRC_ProcessSample,absin : %.4f\n", absin);
    float s_db = lin_to_db(absin);
    //printf("DualDRC_ProcessSample,s_db : %.4f\n", s_db);
    DualDRC_CalEmergy(d, absin);

    float envRmsDb = lin_to_db(d->envRmsEmergy);
    //printf("DualDRC_ProcessSample,d->envRmsEmergy : %.4f\n", d->envRmsEmergy);
    float gain_db = gain_computer_db(d, envRmsDb);
    //printf("DualDRC_ProcessSample,gain_db : %.4f\n", gain_db);
    Smooth_Gain(d, gain_db);
    //printf("DualDRC_ProcessSample,d->gainSmoothed : %.4f\n", d->gainSmoothed);
    AutoGainLimiter(d, s_db);
    //printf("DualDRC_ProcessSample,d->gainAutoLimiter : %.4f\n", d->gainAutoLimiter);
    float s_o_db = d->gainAutoLimiter + s_db;
    //printf("DualDRC_ProcessSample,s_o_db : %.4f\n", s_o_db);
    //float s_o_db = d->gainSmoothed + d->makeupDb + s_db;
    float s_o_lin = db_to_lin(s_o_db) * sign;
    //printf("DualDRC_ProcessSample,s_o_lin : %.4f\n", s_o_lin);
    return soft_limiter(s_o_lin);
}

/* 处理缓冲区，frames 为 interleaved buffer，channelStates 为 channels 长度的状态指针数组 */
void DualDRC_ProcessBuffer(DualThresholdCompressor* d, float* input, float* output, int length)
{
    if (!input || !d) return;
    float outSample = 0.0f;
    for (int ch = 0; ch < length; ++ch)
    {
        //printf("DualDRC_ProcessBuffer,input data : %.4f\n", input[ch]);
        float inSample = input[ch];
        outSample = DualDRC_ProcessSample(d, inSample);

        output[ch] = outSample;
        env_output[ch] = d->envRmsEmergy;
        smoothdgain_output[ch] = d->gainAutoLimiter;
        //printf("DualDRC_ProcessBuffer,out data : %.4f\n", outSample);
    }

}


void free_dual_threshold_compressor(DualThresholdCompressor* d) {
    free(d);
}


