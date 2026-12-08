/*
 * 基于波长移相干涉的薄膜厚度测量改良算法
 * 参考论文：《波长移相面形解相算法关键技术研究》- 孙涛 (2019)
 *
 * 核心改进：
 * 1. 使用论文公式(5-20)的特殊窗函数抑制多表面干扰（加权36步移相思想）。
 * 2. 使用论文公式(3-6)的离散频谱能量重心法进行高精度频率定位。
 */

#include <iostream>
#include <vector>
#include <cmath>
#include <complex>
#include <algorithm>
#include <numeric>

 // 定义常量
const double PI = 3.14159265358979323846;

class ThinFilmEstimator {
private:
    // 激光器和材料参数
    double start_wavelength_nm; // 起始波长 (lambda_0)
    double tuning_step_nm;      // 单步波长调谐量 (Delta lambda)
    double refractive_index;    // 薄膜折射率 (n)

    // 论文公式 (5-20) 提出的加权36步移相窗函数系数
    // 注意：论文中给出了对称的一半系数或全部，这里完整展开
    const std::vector<double> w36 = {
        1, 5, 15, 35, 70, 126, 210, 330, 490, 690, 926, 1190,
        1470, 1750, 2010, 2260, 2380, 2460,
        2460, 2380, 2260, 2010, 1750, 1470, 1190, 926, 690, 490,
        330, 210, 126, 70, 35, 15, 5, 1
    };

public:
    ThinFilmEstimator(double lambda0, double d_lambda, double n)
        : start_wavelength_nm(lambda0), tuning_step_nm(d_lambda), refractive_index(n) {
    }

    // 对单个像素点的36步光强采样数据进行处理
    double calculateThickness(const std::vector<double>& intensities) {
        if (intensities.size() != 36) {
            std::cerr << "Error: Algorithm requires exactly 36 frames based on Chapter 5." << std::endl;
            return -1.0;
        }
        if (start_wavelength_nm <= 0.0 || tuning_step_nm <= 0.0 || refractive_index <= 0.0) {
            std::cerr << "Error: Invalid laser wavelength, tuning step, or refractive index." << std::endl;
            return -1.0;
        }

        // 1. 加权去直流与加窗处理 (Windowing) - 基于第五章
        // 使用窗函数加权均值去直流，保证加窗后 DFT 在 f = 0 处直流分量严格归零，
        // 同时避免非整数周期下算术均值的矩形窗旁瓣泄漏。
        std::vector<double> weighted_data(36);
        double normalize_factor = 0.0;
        for (double w : w36) normalize_factor += w;

        double weighted_sum = 0.0;
        for (size_t k = 0; k < 36; ++k) {
            weighted_sum += intensities[k] * w36[k];
        }
        double weighted_mean = weighted_sum / normalize_factor;

        for (size_t k = 0; k < 36; ++k) {
            weighted_data[k] = (intensities[k] - weighted_mean) * w36[k] / normalize_factor;
        }

        // 2. 离散傅里叶变换 (DFT) 提取频谱 - 基于第二章频域描述
        // 由于只需要寻找峰值，我们计算模的平方(功率谱)
        int N = 36;
        std::vector<double> power_spectrum(N / 2); // 只需要正半轴

        for (int f = 0; f < N / 2; ++f) {
            std::complex<double> sum(0, 0);
            for (int k = 0; k < N; ++k) {
                double angle = -2.0 * PI * f * k / N;
                sum += std::complex<double>(weighted_data[k] * cos(angle), weighted_data[k] * sin(angle));
            }
            power_spectrum[f] = std::norm(sum); // 实部^2 + 虚部^2
        }

        // 3. 寻找主峰 (Coarse Peak Finding)
        // 忽略直流分量 (f=0)，寻找最大值
        int peak_index = 0;
        double max_val = -1.0;
        for (int f = 1; f < N / 2; ++f) {
            if (power_spectrum[f] > max_val) {
                max_val = power_spectrum[f];
                peak_index = f;
            }
        }

        // 4. 离散频谱能量重心法校正 (Fine Tuning) - 基于第三章 公式(3-6)
        // 利用峰值及其左右相邻点的能量进行重心计算，获得亚像素频率
        double numerator = 0.0;
        double denominator = 0.0;
        int m = 1; // 邻域范围，论文建议 N 取 1 或更大 (原文3.1.3节)

        for (int i = -m; i <= m; ++i) {
            int idx = peak_index + i;
            if (idx >= 1 && idx < (int)power_spectrum.size()) {
                // 公式 (3-6): Sum((k+i) * G_{k+i}) / Sum(G_{k+i})，排除 f = 0 直流格
                numerator += idx * power_spectrum[idx];
                denominator += power_spectrum[idx];
            }
        }

        double corrected_freq_index = 0.0;
        if (denominator != 0) {
            corrected_freq_index = numerator / denominator;
        }
        else {
            corrected_freq_index = peak_index;
        }

        // 5. 计算厚度
        // 根据公式 (5-6) 或 (2-37) 的变体
        // 频率 v 与厚度 T 的关系： v = (2 * n * T * Delta_lambda) / (lambda_0^2) * Total_Steps
        // 但我们在DFT中获得的是归一化频率 f_idx (周期数/总采样时间)
        // 相位变化总量 Delta_Phi = 2 * PI * corrected_freq_index
        // 同时也等于 (4 * PI * n * T * Total_Wavelength_Change) / lambda_0^2

        double total_wavelength_change = tuning_step_nm * N; // 总波长变化量
        double lambda0 = start_wavelength_nm;

        // 推导公式：
        // Phase_Change = 2 * PI * corrected_freq_index (在N个样本内)
        // Phase_Change = (4 * PI * n * T * Total_Delta_Lambda) / lambda0^2
        // => corrected_freq_index = (2 * n * T * Total_Delta_Lambda) / lambda0^2
        // => T = (corrected_freq_index * lambda0^2) / (2 * n * Total_Delta_Lambda)

        // 注意：这里的 total_wavelength_change 对应采样序列的总长度
        // 但通常 DFT 的频率 index k 对应的是在采样周期 N 内的周期数
        // 修正系数：由于是离散采样，单步的相位移 delta_delta = (4 * PI * n * T * step) / lambda^2
        // 总相位移 = delta_delta * N = 2 * PI * corrected_freq_index

        double thickness_nm = (corrected_freq_index * std::pow(lambda0, 2)) /
            (2.0 * refractive_index * total_wavelength_change);

        return thickness_nm;
    }
};

int main() {
    // 0.5 mm 薄板仿真自测：步进按目标周期数反推，使 36 帧内约有 4 个干涉周期，
    // 主峰落在第 4 个频率分辨率上，与直流主瓣分开。
    // 注：实际工程测量时真实厚度未知，需根据预计厚度范围与激光器无跳模调谐能力设定固定 step。
    double lambda0 = 632.8;      // 中心波长 (nm)
    double n = 1.5;              // 折射率
    double true_thickness = 500000.0; // 真实厚度 0.5 mm = 500,000 nm
    const int frames = 36;
    const double target_cycles = 4.0;
    double step = (target_cycles * lambda0 * lambda0) /
        (2.0 * n * true_thickness * frames);

    ThinFilmEstimator estimator(lambda0, step, n);

    // 模拟生成36步移相干涉光强数据 (I = I0 + I0*gamma*cos(phi))
    // 参考公式 (5-10)
    std::vector<double> simulated_intensities(36);
    double initial_phase = 0.0; // 初始相位

    // 理论相移量 (每一步)
    double delta_phi_step = (4 * PI * n * true_thickness * step) / (lambda0 * lambda0);

    std::cout << "理论单步相移 (rad): " << delta_phi_step << std::endl;
    std::cout << "预期频谱峰值位置: " << (delta_phi_step * 36) / (2 * PI) << std::endl;

    // 生成数据 (加入少量噪声模拟真实环境)
    for (int k = 0; k < 36; ++k) {
        double phase = initial_phase + k * delta_phi_step;
        // 模拟：直流分量100，调制度0.8，加入正弦信号
        // 实际中可能包含多表面反射，此处模拟主厚度频率信号
        double noise = 0.05 * std::sin(0.7 * k);
        simulated_intensities[k] = 100.0 * (1.0 + 0.8 * cos(phase)) + noise;
    }

    // 执行改良算法
    double measured_thickness = estimator.calculateThickness(simulated_intensities);

    // 输出结果
    std::cout << "------------------------------------------------" << std::endl;
    std::cout << "真实厚度: " << true_thickness / 1000.0 << " um" << std::endl;
    std::cout << "测量厚度: " << measured_thickness / 1000.0 << " um" << std::endl;

    double error = std::abs(measured_thickness - true_thickness);
    const double error_limit_nm = 1000.0; // 1 um
    std::cout << "误差: " << error << " nm" << std::endl;
    std::cout << "误差阈值: " << error_limit_nm << " nm" << std::endl;
    std::cout << "------------------------------------------------" << std::endl;

    if (error > error_limit_nm) {
        std::cerr << "未通过: 误差超过 " << error_limit_nm << " nm" << std::endl;
        return 1;
    }

    std::cout << "通过: 误差在 " << error_limit_nm << " nm 以内" << std::endl;
    return 0;
}