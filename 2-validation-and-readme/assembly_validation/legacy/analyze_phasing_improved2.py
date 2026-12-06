import pandas as pd
import sys

def analyze_phasing(vcf_file, phase_file, output_file, window_size=1000000, step_size=100000):
    # 读取分相区间文件
    phase_data = pd.read_csv(phase_file, sep="\t")

    # 读取VCF文件
    vcf_data = pd.read_csv(vcf_file, sep="\t", header=None, comment="#")

    # 筛选符合条件的行
    filtered_data = vcf_data[(vcf_data[8].str.contains("PS")) & (vcf_data[5] > 10)]

    # 初始化结果列表
    results = []

    # 遍历每个分相区间
    for _, phase_interval in phase_data.iterrows():
        start_pos = phase_interval["Start_Pos"]
        end_pos = phase_interval["End_Pos"]
        majority_phase = phase_interval["Majority_Phase"]

        # 在分相区间内部滑动窗口
        for window_start in range(start_pos, end_pos, step_size):
            window_end = window_start + window_size
            if window_end > end_pos:
                window_end = end_pos  # 避免窗口超出分相区间

            # 筛选当前窗口内的行
            window_data = filtered_data[
                (filtered_data[1] >= window_start) & (filtered_data[1] < window_end)
            ]

            # 计算1|0和0|1的比例
            total_rows = len(window_data)
            if total_rows == 0:
                # 如果窗口内没有符合条件的行，则比例为0
                ratio_1_0 = 0.0
                ratio_0_1 = 0.0
            else:
                # 统计1|0和0|1的数量
                count_1_0 = window_data[9].str.startswith("1|0").sum()
                count_0_1 = window_data[9].str.startswith("0|1").sum()

                # 计算比例
                ratio_1_0 = count_1_0 / total_rows
                ratio_0_1 = count_0_1 / total_rows

            # 将结果添加到列表中
            results.append([window_start, window_end, ratio_1_0, ratio_0_1, majority_phase, total_rows])

    # 将结果保存为TSV文件
    results_df = pd.DataFrame(
        results,
        columns=["Start_Pos", "End_Pos", "Ratio_1_0", "Ratio_0_1", "Majority_Phase", "Valid_Phase_Count"],
    )
    results_df.to_csv(output_file, sep="\t", index=False)

    print(f"Results saved to {output_file}")

# 从命令行获取输入文件和输出文件路径
if __name__ == "__main__":
    if len(sys.argv) != 6:
        print("Usage: python analyze_phasing.py <vcf_file> <phase_file> <output_file> <window_size> <step_size>")
        sys.exit(1)

    vcf_file = sys.argv[1]
    phase_file = sys.argv[2]
    output_file = sys.argv[3]
    window_size = int(sys.argv[4])  # 窗口大小
    step_size = int(sys.argv[5])    # 滑动步长

    analyze_phasing(vcf_file, phase_file, output_file, window_size, step_size)
