import matplotlib.pyplot as plt
import numpy as np
import csv
import os
from pathlib import Path

def read_sl_data(filename):
    """读取s-l坐标系路径数据（不使用pandas）"""
    try:
        s_values = []
        l_values = []
        dl_values = []
        ddl_values = []
        
        with open(filename, 'r', encoding='utf-8') as f:
            reader = csv.reader(f)
            headers = next(reader)  # 跳过标题行
            
            for row in reader:
                if len(row) >= 4:
                    s_values.append(float(row[0]))
                    l_values.append(float(row[1]))
                    dl_values.append(float(row[2]))
                    ddl_values.append(float(row[3]))
        
        print(f"✓ 成功读取: {filename}")
        print(f"  数据点数: {len(s_values)}")
        print(f"  路径长度: s ∈ [{min(s_values):.1f}, {max(s_values):.1f}]")
        print(f"  横向偏移: l ∈ [{min(l_values):.3f}, {max(l_values):.3f}]")
        
        return {
            's': np.array(s_values),
            'l': np.array(l_values),
            'dl': np.array(dl_values),
            'ddl': np.array(ddl_values)
        }
    except FileNotFoundError:
        print(f"✗ 文件未找到: {filename}")
        return None
    except Exception as e:
        print(f"✗ 读取文件错误: {e}")
        return None

def plot_sl_comprehensive(data, title_suffix=""):
    """绘制全面的s-l坐标系路径分析图"""
    fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(15, 12))
    
    s = data['s']
    l = data['l']
    dl = data['dl']
    ddl = data['ddl']
    
    # 1. 横向偏移图
    ax1.plot(s, l, 'b-', linewidth=3, label='横向偏移 l(s)', alpha=0.8)
    ax1.plot(s[0], l[0], 'go', markersize=10, 
             label='起点', markeredgewidth=2, markeredgecolor='black')
    ax1.plot(s[-1], l[-1], 'ro', markersize=10, 
             label='终点', markeredgewidth=2, markeredgecolor='black')
    
    # 标记关键点
    key_points = len(s) // 5
    for i in range(0, len(s), key_points):
        if i < len(s):
            ax1.plot(s[i], l[i], 'ko', markersize=4, alpha=0.6)
            if i % (2 * key_points) == 0:  # 减少标注密度
                ax1.annotate(f's={s[i]:.1f}', 
                            (s[i], l[i]),
                            xytext=(5, 5), textcoords='offset points',
                            fontsize=8, alpha=0.7)
    
    ax1.set_xlabel('弧长 s')
    ax1.set_ylabel('横向偏移 l')
    ax1.set_title(f'横向偏移 vs 弧长 {title_suffix}', fontsize=14, fontweight='bold')
    ax1.grid(True, alpha=0.3)
    ax1.legend()
    
    # 2. 一阶导数（横向速度）
    ax2.plot(s, dl, 'g-', linewidth=2, label='dl/ds')
    ax2.fill_between(s, dl, alpha=0.3, color='green')
    
    # 标记极值点
    max_dl_idx = np.argmax(np.abs(dl))
    ax2.plot(s[max_dl_idx], dl[max_dl_idx], 'ro', markersize=8)
    ax2.annotate(f'最大斜率: {dl[max_dl_idx]:.4f}',
                (s[max_dl_idx], dl[max_dl_idx]),
                xytext=(10, 10), textcoords='offset points',
                bbox=dict(boxstyle="round,pad=0.3", fc="yellow", alpha=0.7),
                fontsize=9)
    
    ax2.set_xlabel('弧长 s')
    ax2.set_ylabel('一阶导数 dl/ds')
    ax2.set_title('横向速度（一阶导数）', fontsize=14, fontweight='bold')
    ax2.grid(True, alpha=0.3)
    ax2.legend()
    
    # 3. 二阶导数（横向加速度）
    ax3.plot(s, ddl, 'r-', linewidth=2, label='d²l/ds²')
    ax3.fill_between(s, ddl, alpha=0.3, color='red')
    
    # 标记极值点
    max_ddl_idx = np.argmax(np.abs(ddl))
    ax3.plot(s[max_ddl_idx], ddl[max_ddl_idx], 'ro', markersize=8)
    ax3.annotate(f'最大曲率变化: {ddl[max_ddl_idx]:.4f}',
                (s[max_ddl_idx], ddl[max_ddl_idx]),
                xytext=(10, 10), textcoords='offset points',
                bbox=dict(boxstyle="round,pad=0.3", fc="yellow", alpha=0.7),
                fontsize=9)
    
    ax3.set_xlabel('弧长 s')
    ax3.set_ylabel('二阶导数 d²l/ds²')
    ax3.set_title('横向加速度（二阶导数）', fontsize=14, fontweight='bold')
    ax3.grid(True, alpha=0.3)
    ax3.legend()
    
    # 4. 曲率分析
    # 计算曲率 (对于小角度近似)
    curvature = ddl / (1 + dl**2)**1.5
    ax4.plot(s, curvature, 'purple', linewidth=2, label='曲率 κ')
    
    # 标记最大曲率点
    max_curvature_idx = np.argmax(np.abs(curvature))
    ax4.plot(s[max_curvature_idx], curvature[max_curvature_idx], 
             'ro', markersize=8)
    
    max_curvature = curvature[max_curvature_idx]
    min_radius = 1.0 / abs(max_curvature) if abs(max_curvature) > 1e-6 else float('inf')
    
    ax4.annotate(f'最大曲率: {max_curvature:.4f}\n最小半径: {min_radius:.1f}',
                (s[max_curvature_idx], curvature[max_curvature_idx]),
                xytext=(10, 10), textcoords='offset points',
                bbox=dict(boxstyle="round,pad=0.3", fc="lightblue", alpha=0.7),
                fontsize=9)
    
    ax4.set_xlabel('弧长 s')
    ax4.set_ylabel('曲率 κ')
    ax4.set_title('路径曲率', fontsize=14, fontweight='bold')
    ax4.grid(True, alpha=0.3)
    ax4.legend()
    
    plt.tight_layout()
    return fig

def plot_sl_comparison(files_dict):
    """比较多个路径文件"""
    fig, axes = plt.subplots(2, 2, figsize=(16, 12))
    axes = axes.flatten()
    
    colors = ['blue', 'red', 'green', 'orange', 'purple']
    linestyles = ['-', '--', '-.', ':']
    
    for idx, (scenario, filepath) in enumerate(files_dict.items()):
        if idx >= len(axes):
            break
            
        data = read_sl_data(filepath)
        if data is not None:
            color = colors[idx % len(colors)]
            linestyle = linestyles[idx % len(linestyles)]
            
            axes[0].plot(data['s'], data['l'], color=color, linestyle=linestyle, 
                        linewidth=2, label=scenario)
            axes[1].plot(data['s'], data['dl'], color=color, linestyle=linestyle, 
                        linewidth=2, label=scenario)
            axes[2].plot(data['s'], data['ddl'], color=color, linestyle=linestyle, 
                        linewidth=2, label=scenario)
            
            # 计算曲率
            curvature = data['ddl'] / (1 + data['dl']**2)**1.5
            axes[3].plot(data['s'], curvature, color=color, linestyle=linestyle, 
                        linewidth=2, label=scenario)
    
    # 设置子图标题和标签
    axes[0].set_title('横向偏移比较', fontweight='bold')
    axes[0].set_ylabel('横向偏移 l')
    axes[0].grid(True, alpha=0.3)
    axes[0].legend()
    
    axes[1].set_title('一阶导数比较', fontweight='bold')
    axes[1].set_ylabel('dl/ds')
    axes[1].grid(True, alpha=0.3)
    axes[1].legend()
    
    axes[2].set_title('二阶导数比较', fontweight='bold')
    axes[2].set_ylabel('d²l/ds²')
    axes[2].set_xlabel('弧长 s')
    axes[2].grid(True, alpha=0.3)
    axes[2].legend()
    
    axes[3].set_title('曲率比较', fontweight='bold')
    axes[3].set_ylabel('曲率 κ')
    axes[3].set_xlabel('弧长 s')
    axes[3].grid(True, alpha=0.3)
    axes[3].legend()
    
    plt.tight_layout()
    return fig

def print_statistics(data, scenario_name):
    """打印路径统计信息"""
    if data is None:
        return
    
    s = data['s']
    l = data['l']
    dl = data['dl']
    ddl = data['ddl']
    
    print(f"\n📊 {scenario_name} 路径统计:")
    print("=" * 50)
    
    # 基本统计
    total_length = s[-1] - s[0]
    max_lateral = np.max(l)
    min_lateral = np.min(l)
    
    print(f"路径长度: {total_length:.2f}")
    print(f"横向偏移范围: [{min_lateral:.4f}, {max_lateral:.4f}]")
    print(f"最大横向偏移: {max_lateral:.4f}")
    
    # 导数统计
    max_dl = np.max(np.abs(dl))
    max_ddl = np.max(np.abs(ddl))
    
    print(f"最大一阶导数: {max_dl:.6f}")
    print(f"最大二阶导数: {max_ddl:.6f}")
    
    # 曲率统计
    curvature = ddl / (1 + dl**2)**1.5
    max_curvature = np.max(np.abs(curvature))
    min_radius = 1.0 / max_curvature if max_curvature > 1e-6 else float('inf')
    
    print(f"最大曲率: {max_curvature:.6f}")
    print(f"最小转弯半径: {min_radius:.2f}")
    
    # 平滑度评估
    curvature_change = np.sum(np.abs(np.diff(curvature)))
    smoothness_score = 1.0 / (1.0 + curvature_change)
    
    print(f"曲率变化总和: {curvature_change:.4f}")
    print(f"平滑度评分: {smoothness_score:.4f} (越高越好)")

def main():
    """主函数"""
    print("🚗 s-l 坐标系路径可视化工具")
    print("=" * 50)
    
    # 检查文件是否存在
    csv_files = {
        "主路径": "path_sl_results.csv",
        "平滑曲线": "scenario1_curve.csv", 
        "直线行驶": "scenario2_straight.csv",
        "避障场景": "scenario3_obstacle.csv"
    }
    
    existing_files = {}
    for scenario, filename in csv_files.items():
        if Path(filename).exists():
            existing_files[scenario] = filename
            print(f"✓ 找到: {filename} ({scenario})")
        else:
            print(f"✗ 未找到: {filename}")
    
    if not existing_files:
        print("\n❌ 没有找到任何CSV文件，请先运行C++优化器生成数据。")
        return
    
    # 绘制单个文件的详细分析
    for scenario, filename in existing_files.items():
        data = read_sl_data(filename)
        if data is not None:
            print(f"\n📈 正在绘制 {scenario}...")
            fig = plot_sl_comprehensive(data, f"- {scenario}")
            output_file = filename.replace('.csv', '_analysis.png')
            plt.savefig(output_file, dpi=300, bbox_inches='tight')
            print(f"✓ 图表已保存: {output_file}")
            plt.show()
            
            # 打印统计信息
            print_statistics(data, scenario)
    
    # 如果多个文件存在，绘制比较图
    if len(existing_files) > 1:
        print(f"\n🔄 绘制 {len(existing_files)} 个场景的比较图...")
        fig_compare = plot_sl_comparison(existing_files)
        plt.savefig('path_comparison.png', dpi=300, bbox_inches='tight')
        print("✓ 比较图已保存: path_comparison.png")
        plt.show()
    
    print(f"\n🎉 可视化完成！共处理 {len(existing_files)} 个场景。")

if __name__ == "__main__":
    main()