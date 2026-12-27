# 网格精细化(adaptive mesh refinement)开发文档

给开发 Agent 的交接规格。2026-12-27 由本轮试用整理;用户已定的决定用 **【用户已定】** 标出,
不确定的用 **【待确认】** 标出。

---

## 0. 一句话

在"模型库 + 组合枚举/贝叶斯链"的拟合框架上,加一个**包在求解器外面的逐级细化循环**:
拟合一次 → 围绕当前最优把每个成分的模型库 refine(窗口 = `span`×旧步长,新步长 = 旧步长÷`step`)
→ 用细化后的库再拟合,直到 chi2 增益低于 `min_chi2_gain` 或级数用尽(`max_levels`)。

## 1. 为什么(科学动机,实测数字)

- 网格拟合法的强项是**找到全局最优**(枚举把每个组合精确算一遍);弱点是单级网格的分辨率
  限制后验的表达。
- 贝叶斯链在离散大空间里**找不到全局最优**(NGC3351 实测:链最优 chi2 55.96 对枚举 3.555);
  链的价值是在**细化后的网格上采样**。
- 分工:**粗网格枚举找最优,逐级细化定位,链在细化后的网格上采样**。
- NGC3351 实测(双成分,10 条线):粗库(0.2 dex)13.45 → 细库(0.05 dex)3.555 →
  级 2(0.0125)2.155 → 级 3(0.0031)2.055,增益 <0.1 停;单成分 94.49。
  **双成分压倒性胜出(ΔlogZ ≈ +48.8)**,网格对解完全定位(第 4 级纹丝不动)。

## 2. 现状:原型已在 refactor 分支,本次开发 = 硬化 + 改默认 + 扩展

**不是从零重写。** 原型已经过 NGC3351 真实数据实战(2026-12-23 至 27,需求文档 12.25/12.26 节)。
本分支现状(开发 Agent 先读这几处):

| 部件 | 位置 | 状态 |
|---|---|---|
| 配置键 `adaptive: {max_levels, min_chi2_gain, span, step}` | `src/michi2/config.py`(SCHEMA,默认 max_levels 1=关、min_chi2_gain 0.1、**span 3.0、step 2.0**) | 可用;默认已改(见 D1) |
| 逐级细化编排 | `src/michi2/fit.py`:`adaptive()`、`refined_libraries()`、`_corners_of_the_levels()` | 可用 |
| 围绕最优生成细化配方 | `src/michi2/makelib/_refine.py`:`refine_recipe`、`recipe_of_library`(从库头 RECIPE> 行)、`_made_fine`、`_of_axis`、`_best_values`、`_parameters_of_grid` | 可用 |
| `michi2 makelib lvg --refine` 命令行 | `src/michi2/cli.py`(`--refine-span` 默认 3、`--refine-step` 默认 2) | 可用;默认已改 |
| 各层级 corner 收集 + 叠图 | `fit.py` 的 `_corners_of_the_levels` + `plotting.corner_density_levels` | 可用 |
| 端到端测试 | `tests/test_makelib_refine.py`(枚举与链各一条) | 可用 |

相关提交(读法:`git show`):4076f47(--refine)、3801843(adaptive 编排)、6921d38(层级
corner 收集 + mcmc starts 剥离)、e58ff50(`_smoothed` 转置修复)、b45d7fe(叠图抽样封顶)、
205eb1c/f7c9488(corner 物理布局)。

**【用户已定】D1 默认值:`span` 2.0→**3.0**、`step` 4.0→**2.0**——每轴点数保持 7**
(`round(3×2)+1 = 7`;用户先提 1.5/2,点数会掉到 4,改定 3/2)。改动点四处:`config.py` SCHEMA
两个 default、`_refine.refine_recipe` 签名、`cli.py` 两个 argparse 默认与 help 文本、
`docs/user_guide.md` 的 `adaptive` 键表格。两者**已经是用户可配置键**(配置里
`adaptive.span/step`,命令行 `--refine-span/--refine-step`),本条只改"未显式给出时的默认";
显式给出值的旧配置(如 NGC3351 的 1.5/4)行为不变。**已落地(2026-12-27)**:SCHEMA、
`refine_recipe` 签名、命令行的两个回退与 help 已一并改齐;e43f56d 先改的是本文与 guide,
代码随后补上。

**D1 的连带后果(写进 PR 描述并知会用户)**:每级步长**减半**(原 ÷4)、每级窗口 **3 个旧步长**
(原 1.5)——窗口宽一倍,**各级窗沿截断后验的风险减半**(NGC3351 的 T_1 在级 2 窗右缘仍在涨,
就是截断的实例;用户"第四级参数范围过小"的观感主要是窗截断,不是深度本身)。从粗库 0.2 dex
到 0.0125 dex 需 4 级(原 2 级),每级库大小不变(7⁵ = 16 807),RADEX 轮数多两级(每库分钟级,
可接受)。**最终深度仍由增益判据控制**(`min_chi2_gain`),不是级数硬定——NGC3351 复算预测
仍在 ~0.01–0.03 dex 处停。

## 3. 行为契约(硬化时必须保持;已有测试钉着一部分)

1. 配置键与默认:`adaptive: {max_levels: 1(关), min_chi2_gain: 0.1, span: 3.0, step: 2.0}`。
2. 细化语义:窗口 = `span`×旧步长、中心 = 当前最优;等差轴 ±0.5×窗口,等比轴
   `ratio^(±0.5×span)`;每轴点数 = `round(span×step)+1`;窗口越出旧范围**夹回并记警告**
   (那往往是先验边界在说话)。
3. 等差/等比轴自动判别(`_made_fine`:比较相邻比值的离散度与相邻差的离散度);
   best 值换算回轴单位(配方 model 表达式,如 10**log_T_kin),离轴 >5% 记警告。
4. 每层拟合完整落在 `adaptive/level_n/`(core/、tables/、plots/ 齐全);库在该层的
   `library_k/`;返回**最深一级**的拟合结果。
5. 顶层 `plots/` 收集:`corner_density_level_n.pdf`、`corner_grid_level_n.pdf`(各层自己的
   corner 拷贝)+ `corner_levels.pdf`(多层级叠图,最细层带密度底图;每组抽样封顶 20000)。
6. mcmc 作层求解器时:**`solver.mcmc.start_combinations` 只属于第一级网格的索引空间**,
   细化层的配置必须剥离它(组合号不改指就是指向别的物理点)——已实现,测试钉住。
7. 收敛停机:增益 < `min_chi2_gain` 即停并说明;级数用尽也停并说明;两者返回值相同语义
   (最深一级)。
8. 科学口径:refine 围绕的是 `bestfit.json`(边缘化最优)——这是**产品语义**(实测它不被
   粗配方钉在先验边界上的值拖动,比驱动脚本"细化粗配方"低 0.3 dex 级别的 chi2);不要改成
   samples.csv 的剖面最优。

## 4. 扩展项(按优先级;**【待确认】**哪些进本次)

- **E1 refine 库缓存——已落地(2026-12-27)**:`_radex.py` 的 `Radex` 键 = RADEX
  输入(不含输出路径)+ 分子数据文件 SHA + 可执行文件 SHA + **本代码的 SHA**
  (`_radex.py`/`_lvg.py`,改代码不服务旧结果);目录 `~/.michi2/cache/radex`
  (`$MICHI2_CACHE`、`$MICHI2_NO_CACHE`、`--no-cache`);只缓存输出文件自己能判收敛的
  run(命中即等价);命中数打日志。E3 的前置已就绪。
- **E2 SED kind 的 refine**:现在 `refine_recipe` 明确只收 `kind: lvg`(raise)。SED 模板库
  的轴同样有 span/step 语义,但 bestfit 的参数到轴的映射不同——先出小设计再动。
- **E3 批量逐像素 adaptive**:每像素窗口不同,库数量爆炸——必须先有 E1(已就绪),且建议
  "每像素共享粗库 + 只细化落窗的子网格"的设计。先设计评审,不要直接写。
- **E4 运行档案——已落地(2026-12-27)**:adaptive 收尾把各级 refined recipe 与库的
  路径+SHA256 并入顶层 `run.resolved.yaml` 的 `provenance.files`(初始库本就在其中),
  审计不再翻层目录。
- **E5 per-axis span/step**:个别轴想要不同细化节奏。暂不做,留接口即可。

## 5. 实测的坑(开发必读;细节在需求文档 12.25/12.26 节与工作区 README)

- **RADEX 无缓存**:见 E1;重复 refine 同一窗口 = 全部重烧。
- **两份"最优"**:`bestfit.json` = 边缘化最优;`samples.csv` 最小 chi2 = 剖面最优。
  refine 用前者;两者可以不同(NGC3351:marginal 2.0554 / profile 2.0412,差 ~0.014,
  是口径不是矛盾)。
- **组合号索引空间**:start_combinations/极小号只对产生它们的库有效;换库(细化层)必须
  重新取或剥离——飞过一次(链被放到错误的物理点,最优差到 36.67)。
- **多模态截断**:细化窗口锁住上一级最优所在分支,级 1 后验里的其他分支(NGC3351:
  T 9.7–10.9 的 47% 质量)在细化层**窗外**——这是方法的固有属性,corner_levels 叠图
  就是为把这件事画出来;不要"修"它。
- **绘图内存**:`corner_density_levels` 每组抽样封顶 20000(10 万 draws 的核矩阵数 GB,
  进程被硬杀过,无错误输出);`_smoothed` 已修转置([y,x] 索引,2-D panel 要有定向测试)。
- **终端管道**:michi2 的输出不能接 `| head`(SIGPIPE 杀掉正在跑的拟合)。

## 6. 验收标准

1. 全量 pytest 绿(当前 ~370 条;仓库规矩:按文件名暂存、全量跑、提交前扫三个禁词、
   C++ 改动先过 GCC 15——本项预计纯 Python)。
2. 行为回归:NGC3351 实测路径可复现(细库 3.555 起步,逐级细化收敛停;每级 corner 与
   `corner_levels.pdf` 落盘;`start_combinations` 在细化层被剥离)。
3. D1 之后:未显式给 span/step 的新跑,每轴 7 点不变、步长逐级减半(窗 3 个旧步长);显式给出的旧跑不变。
4. `docs/user_guide.md` 的 adaptive 行与 `--refine-*` help 文本与新默认一致。

## 7. 给开发 Agent 的环境与流程

- 仓库:`~/Cloud/Github/Crab.Toolkit.michi2`,`refactor` 分支;包 6.0.0.dev0 未发布,
  试用环境 `~/.venv/michi2` 是**可编辑安装**(代码改动即时生效)。
- 测试:`python -m pytest tests/…`(样例 fixture:tests/fake_radex.py,不要真 RADEX);
  全量 ~370 条,跑前按文件名 `git add`,提交信息扫描三个禁词(见需求文档开头,只数个数)。
- 实战数据在仓库外(`NGC3351-LVG/output/michi2_lvg/`),不进仓库;它的 README
  (`NGC3351-LVG/code/michi2_lvg/README.md`)记录了全部实测语义。
- 拿不准的行为:先读 `docs/refactor/requirements.md` 12.25/12.26 节(试用全程记录),
  再问用户;科学公式与默认值的改动**先报告再动手**。
