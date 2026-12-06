import pandas as pd
import sys

def analyze_phasing(input_file, output_file, window_size=11, min_num_rows=0):
    # 读取VCF文件
    vcf_data = pd.read_csv(input_file, sep="\t", header=None, comment="#")

    # 筛选符合条件的行
    filtered_data = vcf_data[(vcf_data[8].str.contains("PS")) & (vcf_data[5] > 10)]

    # 初始化变量
    phase_intervals = []
    current_interval = []
    current_majority_phase = None
    current_ps = None  # 当前分相区间的PS值

    # 遍历筛选后的数据，确定分相区间
    for i in range(len(filtered_data)):
        current_row = filtered_data.iloc[i]
        current_phase = current_row[9].split(":")[0]  # 第10列的第一个字段
        current_ps_value = current_row[9].split(":")[5]  # 第10列的第六个字段（PS值）

        # 初始化第一个区间
        if current_majority_phase is None:
            current_majority_phase = current_phase
            current_ps = current_ps_value
            current_interval.append(current_row)
            continue

        # 如果PS值发生变化，则结束当前区间，开始新的区间
        if current_ps_value != current_ps:
            phase_intervals.append((current_majority_phase, current_interval))
            current_interval = [current_row]
            current_majority_phase = current_phase
            current_ps = current_ps_value
            continue

        # 将当前行加入当前区间
        current_interval.append(current_row)

        # 如果当前区间的行数达到窗口大小，则判断是否结束当前区间
        if len(current_interval) >= window_size:
            # 获取窗口内的分相结果
            window_phases = [row[9].split(":")[0] for row in current_interval[-window_size:]]

            # 统计窗口内分相结果的分布
            phase_counts = {phase: window_phases.count(phase) for phase in set(window_phases)}

            # 判断窗口内是否多数行的分相结果与当前区间的主要分相一致
            if phase_counts.get(current_majority_phase, 0) >= window_size / 2:
                # 当前区间继续
                pass
            else:
                # 当前区间结束，开始新的区间
                phase_intervals.append((current_majority_phase, current_interval))
                current_interval = []
                current_majority_phase = None
                current_ps = None

    # 添加最后一个区间
    if current_interval:
        phase_intervals.append((current_majority_phase, current_interval))

    # 计算每个分相区间的起始终止位点、总行数和典型率
    results = []
    for majority_phase, interval in phase_intervals:
        # 检查interval是否为空
        if not interval:
            print(f"Warning: Empty interval for majority phase {majority_phase}")
            continue  # 跳过空区间

        # 计算典型率
        phases = [row[9].split(":")[0] for row in interval]
        minority_phase = "1|0" if majority_phase == "0|1" else "0|1"
        minority_count = phases.count(minority_phase)
        total_rows = len(phases)

        # 检查total_rows是否为0，避免除以零错误
        if total_rows == 0:
            typical_rate = 0.0
        else:
            typical_rate = minority_count / total_rows

        # 获取起始终止位点和总行数
        start_pos = interval[0][1]
        end_pos = interval[-1][1]
        num_rows = len(interval)

        # 将结果添加到列表中
        results.append([start_pos, end_pos, num_rows, typical_rate, majority_phase])

    # 过滤Num_Rows小于min_num_rows的区间
    results_filtered = [row for row in results if row[2] >= min_num_rows]

    # 将结果保存为TSV文件
    results_df = pd.DataFrame(results_filtered, columns=["Start_Pos", "End_Pos", "Num_Rows", "Typical_Rate", "Majority_Phase"])
    results_df.to_csv(output_file, sep="\t", index=False)

    print(f"Results saved to {output_file}")

# 从命令行获取输入文件和输出文件路径
if __name__ == "__main__":
    if len(sys.argv) != 5:
        print("Usage: python analyze_phasing.py <input_file> <output_file> <window_size> <min_num_rows>")
        sys.exit(1)

    input_file = sys.argv[1]
    output_file = sys.argv[2]
    window_size = int(sys.argv[3])  # 窗口大小
    min_num_rows = int(sys.argv[4])  # 最小行数阈值

    analyze_phasing(input_file, output_file, window_size, min_num_rows)
