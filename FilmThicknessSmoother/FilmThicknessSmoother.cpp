#include <iostream>
#include <vector>
#include <cmath>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <algorithm>

// 定义数据点结构
struct Point3D {
    double x;
    double y;
    double z;
};

class SurfaceSmoother {
private:
    std::vector<Point3D> rawData;
    std::vector<Point3D> smoothedData;

public:
    // 1. 加载数据
    // 使用流式读取，忽略换行符的位置，每读取3个数字作为一个点
    // 这能有效解决OCR结果中换行混乱的问题
    bool loadData(const std::string& filename) {
        std::ifstream file(filename);
        if (!file.is_open()) {
            std::cerr << "Error: Cannot open file " << filename << std::endl;
            return false;
        }

        double val;
        std::vector<double> buffer;
        while (file >> val) {
            buffer.push_back(val);
            if (buffer.size() == 3) {
                rawData.push_back({ buffer[0], buffer[1], buffer[2] });
                buffer.clear();
            }
        }
        if (!buffer.empty()) {
            std::cerr << "Error: trailing numbers are not a complete XYZ point in "
                << filename << std::endl;
            return false;
        }
        if (rawData.empty()) {
            std::cerr << "Error: no points in " << filename << std::endl;
            return false;
        }
        std::cout << "Loaded " << rawData.size() << " points." << std::endl;
        return true;
    }

    // 2. 高斯平滑算法
    // sigma: 平滑力度。值越大越平滑，但可能丢失细节；值越小越接近原始数据。
    // searchRadius: 搜索邻居的半径，通常设为 3 * sigma。
    void applyGaussianSmoothing(double sigma) {
        if (rawData.empty()) return;

        smoothedData = rawData; // 复制坐标，Z值将被更新
        double searchRadius = 3.0 * sigma;
        double sigmaSq2 = 2.0 * sigma * sigma;

        for (size_t i = 0; i < rawData.size(); ++i) {
            double sumWeightedZ = 0.0;
            double sumWeight = 0.0;

            // 遍历所有点寻找邻居
            for (size_t j = 0; j < rawData.size(); ++j) {
                double dx = rawData[i].x - rawData[j].x;
                double dy = rawData[i].y - rawData[j].y;
                double distSq = dx * dx + dy * dy;

                // 如果在搜索半径内
                if (distSq < searchRadius * searchRadius) {
                    // 计算高斯权重
                    double weight = std::exp(-distSq / sigmaSq2);

                    sumWeightedZ += rawData[j].z * weight;
                    sumWeight += weight;
                }
            }

            if (sumWeight > 0.0) {
                smoothedData[i].z = sumWeightedZ / sumWeight;
            }
        }
        std::cout << "Smoothing completed with sigma = " << sigma << std::endl;
    }

    // 3. 导出数据 (CSV格式，方便用Excel查看曲线)
    void saveToCSV(const std::string& filename) {
        std::ofstream file(filename);
        if (!file.is_open()) {
            std::cerr << "Error: Cannot write " << filename << std::endl;
            return;
        }
        file << "X,Y,Original_Z,Smoothed_Z\n";
        file << std::fixed << std::setprecision(3);

        for (size_t i = 0; i < rawData.size(); ++i) {
            file << rawData[i].x << ","
                << rawData[i].y << ","
                << rawData[i].z << ","
                << smoothedData[i].z << "\n";
        }
        std::cout << "Data saved to " << filename << std::endl;
    }

    // 邻域平均偏差超过 threshold 时，把该点 Z 拉回邻域平均。
    // 半径按当前数据的 X 间距（约 20）覆盖一圈邻居。
    void removeOutliers(double threshold = 1.0) {
        if (rawData.size() < 3)
            return;

        const double radius = 25.0;
        const double radius_sq = radius * radius;
        std::vector<Point3D> cleaned = rawData;
        int pulled = 0;

        for (size_t i = 0; i < rawData.size(); ++i) {
            double sum_z = 0.0;
            int count = 0;
            for (size_t j = 0; j < rawData.size(); ++j) {
                if (i == j)
                    continue;
                double dx = rawData[i].x - rawData[j].x;
                double dy = rawData[i].y - rawData[j].y;
                if (dx * dx + dy * dy <= radius_sq) {
                    sum_z += rawData[j].z;
                    ++count;
                }
            }
            if (count == 0)
                continue;
            double mean_z = sum_z / count;
            if (std::abs(rawData[i].z - mean_z) > threshold) {
                cleaned[i].z = mean_z;
                ++pulled;
            }
        }

        rawData.swap(cleaned);
        std::cout << "Outlier pull-back: " << pulled << " points (threshold "
            << threshold << ")" << std::endl;
    }
};

int main() {
    SurfaceSmoother smoother;

    // 假设OCR数据保存为 input.txt
    // 请确保 input.txt 中只包含数字，去除 "Start of PDF" 等文字
    if (!smoother.loadData("input.txt")) {
        std::cerr << "Please provide 'input.txt' with XYZ numbers in groups of three." << std::endl;
        return 1;
    }

    smoother.removeOutliers(1.0);

    // Sigma = 10：X 间距约 20、Y 间距约 5，各向同性核在两个方向力度不同，先保持这一档。
    smoother.applyGaussianSmoothing(10.0);
    smoother.saveToCSV("output.csv");
    return 0;
}