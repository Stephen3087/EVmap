import cv2
import numpy as np
import matplotlib.pyplot as plt

# 热图数值范围
vmin = -3.177301365979694
vmax = 4.310136746949021

# 使用cv2生成ColorBar渐变图像
# 创建256级灰度渐变条（纵向），从上到下对应vmax到vmin
height, width = 512, 80
gradient = np.linspace(255, 0, height, dtype=np.uint8).reshape(height, 1)
gradient = np.tile(gradient, (1, width))

# 应用COLORMAP_JET
colorbar_img = cv2.applyColorMap(gradient, cv2.COLORMAP_JET)
colorbar_img = cv2.cvtColor(colorbar_img, cv2.COLOR_BGR2RGB)

# 使用Matplotlib展示
fig, ax = plt.subplots(figsize=(1.5, 6))
ax.imshow(colorbar_img, aspect='auto', origin='upper')

# 调整坐标轴：y轴对应数值范围
# imshow默认y轴从上到下为0~height-1，对应vmax~vmin
tick_positions = []
tick_labels = []
for val in [-3, 0, 3]:
    # 将数值映射到像素位置（vmax在顶部=0，vmin在底部=height-1）
    pos = (vmax - val) / (vmax - vmin) * (height - 1)
    tick_positions.append(pos)
    tick_labels.append(str(val))

ax.set_yticks(tick_positions)
ax.set_yticklabels(tick_labels, fontsize=11)
ax.set_xticks([])
ax.set_ylabel('Expression', fontsize=12)

plt.tight_layout()
plt.savefig('ColorBar_Jet.png', dpi=200, bbox_inches='tight')
plt.show()
