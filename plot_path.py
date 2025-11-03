# plot_path_simple.py
import matplotlib.pyplot as plt

def read_path_data(filename):
    """读取路径数据"""
    s_values = []
    l_values = []
    dl_values = []
    ddl_values = []
    
    try:
        with open(filename, 'r') as f:
            lines = f.readlines()
            # 跳过标题行
            for line in lines[1:]:
                parts = line.strip().split(',')
                if len(parts) >= 4:
                    s_values.append(float(parts[0]))
                    l_values.append(float(parts[1]))
                    dl_values.append(float(parts[2]))
                    ddl_values.append(float(parts[3]))
        return s_values, l_values, dl_values, ddl_values
    except FileNotFoundError:
        print(f"Error: {filename} not found. Run the optimizer first.")
        return [], [], [], []

def plot_path_results():
    # 读取数据
    s, l, dl, ddl = read_path_data('path_results.csv')
    
    if not s:
        return
    
    # 创建子图
    fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(10, 12))
    
    # 绘制路径
    ax1.plot(s, l, 'b-', linewidth=2, label='Path (l)')
    ax1.set_ylabel('Lateral Position (l)')
    ax1.set_title('Optimized Path')
    ax1.grid(True)
    ax1.legend()
    
    # 绘制一阶导数
    ax2.plot(s, dl, 'g-', linewidth=2, label='First Derivative (dl/ds)')
    ax2.set_ylabel('dl/ds')
    ax2.set_title('First Derivative')
    ax2.grid(True)
    ax2.legend()
    
    # 绘制二阶导数
    ax3.plot(s, ddl, 'r-', linewidth=2, label='Second Derivative (d²l/ds²)')
    ax3.set_ylabel('d²l/ds²')
    ax3.set_xlabel('Longitudinal Position (s)')
    ax3.set_title('Second Derivative')
    ax3.grid(True)
    ax3.legend()
    
    plt.tight_layout()
    plt.savefig('path_plot.png', dpi=300)
    plt.show()
    
    print("Plot saved as 'path_plot.png'")

if __name__ == "__main__":
    plot_path_results()