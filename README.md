# Chapter 5: Heterogeneous Agent Models

## 简介

《高级宏观经济学》第五章配套 MATLAB/Dynare 代码，复现 TANK、Aiyagari、Krusell–Smith（KS）和单资产 HANK 模型在课件与讲义中的数值实验。完整模型设定、求解逻辑与结果说明见各子文件夹中的讲义 PDF。

## 目录结构

- `TANK/`：再分配冲击、宽松货币政策冲击及 RANK 对比。
- `Aiyagari/`：平稳均衡、消费与分布迭代、MPC、个体风险与预防性储蓄。
- `KS/`：近似加总与 TFP 冲击下的 RBC 对比。
- `HANK/`：含政府债券模型，货币宽松的总量、分组消费、传导渠道和不平等响应。

每个模型独立包含代码、讲义和 `reference_results/` 中的保存结果；运行生成的数值与图片分别写入该模型的 `results/`、`figures/`。`reference_results/` 不会被重新运行覆盖。

## 运行环境

- MATLAB R2023a、Dynare 7.1（已验证）。
- HANK 求解需要 Optimization Toolbox（`fsolve`）。
- 中文绘图使用 Microsoft YaHei；其他操作系统请改为本机中文字体。

## 使用方法

将 MATLAB 当前文件夹切换到相应模型子文件夹，运行对应入口：

```matlab
TANK_main          % 在 TANK 文件夹
Aiyagari_main      % 在 Aiyagari 文件夹
KS_main            % 在 KS 文件夹
HANK_main          % 在 HANK 文件夹
```

默认使用保存结果重绘课件与讲义图表，无需重新求解。首次从头求解前，将 Dynare 加入路径（按本机安装位置调整）：

```matlab
addpath('C:/Program Files/dynare/7.1/matlab')
HANK_main('solve') % 其他模型同样在入口函数后加 'solve'
```

从头求解会更新 `results/` 和 `figures/`；默认模式始终读取随包保存的基准结果。修改校准请编辑 `tank_calibration.m`、`HA_parameters.m`（Aiyagari 和 KS 各自一份）或 `HANK_parameters.m`，然后执行 `'solve'`。各模型请从各自文件夹运行，无需将整个仓库递归加入 MATLAB 路径。
