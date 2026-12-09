# v05 的基线：计时与剖析（M0）

| | |
|---|---|
| 日期 | 2026-12-10 |
| 机器 | 你的 Mac（Apple Silicon）。v05 是 x86_64 的二进制，经 Rosetta 运行；在原生的 x86_64 机器上绝对值会小一些，各项之间的比例不会变。 |
| 设置 | 都是单线程（`-parallel 1`），除非另注。 |
| 用途 | 新核心在各个里程碑里报告性能时，和这里比较。M1 还会补上 Linux 上的数字。 |

## 1. 每次尝试的耗时

| 算例 | 设置 | 实测 |
|---|---|---|
| LVG 演示（单成分，5576 个模板） | `-sampling 20000`，全部模板都访问 | 51.1 秒，约 9 毫秒一次 |
| LVG 演示 | `-sampling 5000` | 44.1 秒 |
| SED，Arp220（5 个成分，两条默认约束） | `-sampling 600` | 96.2 秒，约 160 毫秒一次 |
| SED，Arp220 | `-sampling 1500` | 241 秒 |

## 2. 时间花在哪里

用系统的采样器对运行中的 v05 各抽样 30 秒。

| | 读取并解析模板的数据块（`loadDataBlock`） | LM（`lmdif1_`） |
|---|---|---|
| LVG 演示 | 工作线程样本的 97.6% | 不到 1% |
| SED，Arp220 | 约 60% | 约 30% |

- SED 的 LM 时间主要在有限差分的 Jacobian（`fdjac2_`）反复调用残差函数上；残差函数里要对约束表达式逐个数据点求值，其中约 7% 的样本是 exprtk 按变量名查符号表。
- 主线程只做监控，全部时间在睡眠。
- Rosetta 下调用栈有一部分无法展开。SED 的两个份额是"出现在调用栈上的样本比例"，量级可信，个位数的百分点不可信。

## 3. 启动和内存

| | 启动耗时（`-sampling 1`） | 峰值内存 |
|---|---|---|
| LVG 库（23 MB 的 ASCII，5576 个模板） | 5.1 秒 | 8 MB |
| SED 的 5 个库（共 80 MB 的 ASCII） | 8.2 秒 | 67 MB |

峰值内存这么小，说明库并不常驻内存。这正是第 2 节的结果：每次尝试都去文件里读一个数据块。

## 4. 对照：线性系数用闭式解

一个 numpy 原型（单线程，没有优化），用同一个 LVG 演示库。

- 单成分的 5576 个状态：最优解与 v05 逐位一致（χ² = 52.3793，模板 3620，a = 179.919）。
- 双成分的 1.55×10⁷ 个组合：1.1 秒，约 0.07 微秒一个状态。
- 最简形式的正规方程在 675 对几乎成比例的模板组合上给出负的 χ²；换成数值稳定的写法之后没有坏值。所以新核心的线性求解必须用稳定的算法，这 675 对组合是固定的测试用例。

## 5. 搜索算法的实际行为

- `-sampling` 不小于状态总数时，v05 访问每一个状态（LVG 演示的 5576 个模板全部访问，由测试证实）。
- 单线程时 v05 是确定性的：同样的命令两次运行，输出逐行相同（LVG 和 SED 都由测试证实）。
- 取点近似均匀随机：中心记的不是最小值的下标，宽度是整个参数范围（`michi2_v05.cpp:372–373`、`:918–919`）。
- 随机数从不播种；多线程时访问的次序不确定。

## 6. 冻结的参考输出和对应的测试

参考输出在 `tests/baseline/`，由 `python tests/baseline/make_baseline.py` 生成。

| 测试 | 内容 | 耗时 |
|---|---|---|
| 测试 | 内容 | 耗时 |
|---|---|---|
| `test_legacy_scripts_compile.py`（第一个） | 被跟踪的 56 个 Python 脚本里 54 个能在 Python 3.13 下编译，另外 2 个是 Python 2 的脚本 | 秒级 |
| `test_legacy_scripts_compile.py`（第二个） | 带解释器声明（shebang）的被跟踪脚本在 git 的索引里有执行位。`michi2-run-SED-fitting-v5` 直接执行 `michi2_filter_flux.py`，它的执行位曾经在索引里丢了，新克隆的仓库跑不了从测光文件开始的 SED 拟合；已修 | 秒级 |
| `test_lvg_demo_pipeline.py`（第一个） | v05 访问全部 5576 个模板，每个模板的 χ² 与冻结值一致（相对误差 10⁻⁹ 以内） | 51 秒 |
| `test_lvg_demo_pipeline.py`（第二个） | 旧的 LVG 绘图脚本在冻结的拟合输出上给出同样的 10 张表 | 5 秒 |
| `test_sed_demo_pipeline.py`（第一个） | v05 的 601 行输出与冻结值逐行一致 | 96 秒 |
| `test_sed_demo_pipeline.py`（第二个） | 旧的 SED 绘图脚本给出同样的 36 张表 | 5 秒 |
| `test_demos.py` | 四个 demo（GN20、Arp220、ID_628146、LVG）各从一个干净的副本出发，按 README 的方式跑通，并且 demo 目录运行后保持不变 | 每个 10–33 秒 |

2026-12-10：`pytest` 10 个测试全部通过，约 4.5 分钟；`pytest -m "not slow"` 4 个测试通过，约 9 秒。

## 7. 怎样重现

```bash
# all tests, including the slow ones
python -m pytest -v
# the slow tests only
python -m pytest -m slow -v
# regenerate the frozen outputs
python tests/baseline/make_baseline.py
# where the time of a running v05 goes (macOS)
sample <pid> 30 -mayDie -file sample.txt
```
