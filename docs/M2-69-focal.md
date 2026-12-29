# M2-69　1.30 mm 与 1.50 mm 合平移半径对照

[按焦段查看](../results/M2-69/focal.csv) · [完整配对](../results/M2-69/comparison.csv) · [统计摘要](../results/M2-69/summary.json) · [边缘拖线与分段积分](M2-70-edge.md)

15 款镜头的 66 种镜头与焦距组合，覆盖 32 个离散焦段，分别模拟 M31、M42，五帧预拍跨度为 90 秒或 180 秒。每个半径独立搜索 264 个工况。固定相同中心质量门槛，两组全部得到相同的轨迹节点和曝光时长，增加 0.1 秒均先触发中央 0.50 px 限制。含误差余量的合平移峰值约 0.360 mm，占 1.30 mm 的 27.7%。这些结果只覆盖随附的合成基准，并不保证真实设备具有相同行程或防撞能力。

## 如何理解余量

合平移按 `hypot(x, y)` 计。两组都保留分轴、滚转、像圈和通道误差条件。[假设参数表](../astrotrack/field_profile.py)仅覆盖这 32 个焦段的 22.5 mm 像圈半径情景。模型附加了 X、Y 各 600 µm 和滚转 1° 的上界，在此情景两个平移分量同时取上界，计入余量后的半径也只约 0.8494 mm。这些参数未经实机标定。

去掉附加上界、将像圈半径假设为 22.7 mm，100 mm 的静态数值反例 `(901, 941) µm` 的合平移约 1.3028 mm。此时两种半径的判定确实不同。该反例仅用于测试约束逻辑。

## 复核和重算

项目根目录使用 Python 3.11 或以上，安装 `pyproject.toml` 中列出的 NumPy、SciPy。自测与随附轨迹的复核可先单独运行。

```sh
python -B -m unittest discover -s tests -p "test_m69_focal.py" -v
python -B scripts/m69_summary.py
```

如需从头生成两套轨迹，在独立副本中按次序运行下列命令，会更新 `results/M2-69/` 中的基准文件。

```sh
python -B scripts/m69_focal.py --workers 4
python -B scripts/m69_focal.py --baseline --workers 4
python -B scripts/m69_summary.py
```

并行任务的完成顺序可能改变 JSONL 行序和文件哈希。比较时按镜头、焦距、目标、预拍跨度配对。更换 1.30 mm 的输入文件后，请按 [M2-70](M2-70-edge.md) 中的顺序重新生成依赖数据，汇总时会核对输入文件的 SHA-256。
