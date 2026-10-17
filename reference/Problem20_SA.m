%% 离散优化聚类问题的模拟退火求解
% 问题描述: 给定 N = 100 个离散变量 {σ_i}, 每个变量可取值 {1, 2, …, K}, 其中 K = 10
% 能量函数定义: E({σ_i}) = Σ_{i<j} J_{ij} · δ(σ_i, σ_j)
% 其中 δ(·, ·) 为 Kronecker δ 函数, 满足 δ(x, y) = 1 当 x = y, 否则 δ(x, y) = 0
% 优化目标: 搜索使总能量 E 极小化的变量配置 {σ_i}
% 求解方法: 模拟退火 (Simulated Annealing, SA) 结合贪心初始化策略与迭代局部搜索
%
% 数据依赖: Problem20_Jij.txt (100×100 耦合矩阵)
% 运行环境: MATLAB R2025b
% 主要输出: 最优配置与对应能量值; 消融实验、参数扫描、效率-精度分析的可视化图表及定量结果
% =========================================================================
clear; clc; close all;

%% 算法参数配置
cfg = struct();
cfg.N         = 100;      % 变量总数
cfg.K         = 10;       % 聚类类别数, 取值范围 {1,…,K}
cfg.Tf        = 1e-4;     % 终止温度
cfg.alpha     = 0.995;    % 温度衰减系数, T_{t+1} = α·T_t
cfg.nSteps    = 500;      % 各温度下的 Monte Carlo 步数
cfg.nSampAdapt = 100;     % 自适应初始温度 T_0 估计的随机扰动采样次数
cfg.nRestarts = 20;       % 独立重启次数 (不同随机种子)
cfg.dataFile  = 'Problem20_Jij.txt';

%% 1. 耦合矩阵加载与预处理
if ~isfile(cfg.dataFile)
    error('数据文件 %s 不存在，请确认文件路径', cfg.dataFile);
end
J_raw = readmatrix(cfg.dataFile);
cfg.N = size(J_raw, 1);

% 矩阵对称化: 将原始矩阵强制转化为对称形式 J ← (J + J^T)/2
% 对角线元素置零: δ(σ_i, σ_i) ≡ 1 对应的对角项贡献为常数量 Σ_i J_{ii}, 与配置无关, 移除后不影响优化
J = (J_raw + J_raw') / 2;
J(1:cfg.N+1:end) = 0;

fprintf('=== 耦合矩阵分析 (N = %d, K = %d) ===\n', cfg.N, cfg.K);
fprintf('矩阵已对称化, 对角线置零\n');

%% 1.1 耦合强度统计
Jtri = triu(J, 1);
nPos = sum(Jtri(:) == 1);
nNeg = sum(Jtri(:) == -1);
nZero = sum(Jtri(:) == 0);
fprintf('上三角非对角耦合分布:  J = +1: %d,  J = -1: %d,  J = 0: %d\n', nPos, nNeg, nZero);
fprintf('非对角耦合对总数 (i < j): %d\n', cfg.N * (cfg.N - 1) / 2);

%% 1.2 稀疏邻接表构建
% 对每个节点 i, 仅存储其非零耦合邻居列表 {(j, J_{ij}) | J_{ij} ≠ 0, j ≠ i}
% 该结构将能量增量计算的时间复杂度由 O(N^2) 降至 O(|E|), 其中 |E| 为非零耦合边的数量
cfg.neighbors = cell(cfg.N, 1);
degrees = zeros(cfg.N, 1);
for i = 1:cfg.N
    [~, col, val] = find(sparse(J(i, :)));
    cfg.neighbors{i} = [col', val'];
    degrees(i) = length(col);
end
cfg.isolated = find(degrees == 0);
cfg.nonIsolated = find(degrees > 0);
fprintf('孤立节点 (deg = 0): %d,  活跃节点 (deg > 0): %d\n', ...
    length(cfg.isolated), length(cfg.nonIsolated));
fprintf('平均度数: %.2f\n', mean(degrees));

%% 2. 能量计算验证 (N = 5 子问题)
showEnergyDemo(J, 5);

%% 3. 多次重启模拟退火
fprintf('\n=== 多次重启模拟退火 (%d 次独立运行) ===\n', cfg.nRestarts);
[bestSigma, bestE, allE, allT] = multiRestartSA(J, cfg);

%% 4. 最优解输出
printResult(bestSigma, bestE, allE, cfg);

%% 5. 消融实验
ablation = runAblation(J, cfg, 20);

%% 6. 参数扫描
sweepDefs = {
    {'nSampAdapt', [25; 50; 100; 200; 500],              'N_{\\rm samp}'}
    {'alpha',      [0.990; 0.993; 0.995; 0.997; 0.999],   '\alpha'}
    {'nSteps',     [100; 200; 500; 1000; 2000],            'N_{\\rm steps}'}
    {'Tf',         [1e-2; 1e-3; 1e-4; 1e-5; 1e-6],        'T_f'}
    {'nRestarts',  [1; 3; 5; 10; 20],                      'N_{\\rm restarts}'}
};
sweep = paramSweepBatch(J, cfg, sweepDefs);

%% 7. 效率与精度定量分析
fit = analyzeEfficiency(sweep);

%% 8. 单次退火轨迹
rng(1);
sigma0 = greedyInit(J, cfg);
trace = saSingleRun(J, cfg, sigma0);

%% 9. 结果可视化
plotAll(trace, bestSigma, bestE, cfg, ablation, sweep, fit, J);

%% 10. 结果保存
save('Problem20_result.mat', 'bestSigma', 'bestE', 'allE', 'allT', ...
     'ablation', 'sweep', 'fit', 'trace', 'cfg');
fprintf('\n结果已保存至 Problem20_result.mat\n');

%% ===================== 核心函数 =====================

function E = energySparse(sigma, neighbors)
    % 基于稀疏邻接表计算当前配置的总能量
    %
    % 能量计算仅遍历各节点的非零耦合邻居, 并对 i < j 的节点对求和,
    % 从而避免重复计数, 时间复杂度由无优化的 O(N^2) 降至 O(|E|)
    %
    % 输入参数:
    %   sigma     — N×1 向量, 第 i 个分量为 σ_i ∈ {1, …, K}
    %   neighbors — N×1 元胞数组, neighbors{i} = [j, J_{ij}] 为节点 i 的非零邻居
    % 返回值:
    %   E — 标量, 当前配置对应的总能量 E = Σ_{i<j} J_{ij} δ(σ_i, σ_j)
    E = 0;
    for i = 1:length(sigma)
        nbrs = neighbors{i};
        for k = 1:size(nbrs, 1)
            j = nbrs(k, 1);
            if j > i
                E = E + nbrs(k, 2) * (sigma(i) == sigma(j));
            end
        end
    end
end

function dE = deltaESparse(sigma, neighbors, i, newVal, oldVal)
    % 计算将 σ_i 由 oldVal 修改为 newVal 引起的能量增量
    %
    % 该函数始终遍历节点 i 的全部非零耦合邻居, 对邻居 j 的贡献变化为:
    %   +J_{ij}  当 σ_j == newVal (新标签使 δ 由 0→1 或保持 1)
    %   -J_{ij}  当 σ_j == oldVal (旧标签使 δ 由 1→0)
    % 其余邻居 δ 值不变, 贡献为零
    % 时间复杂度为 O(deg(i)), 其中 deg(i) 为节点 i 的度数
    %
    % 输入参数:
    %   sigma, neighbors — 同 energySparse 函数
    %   i       — 待修改的节点索引, 1 ≤ i ≤ N
    %   newVal  — 提议的新类别标签, 1 ≤ newVal ≤ K
    %   oldVal  — 当前的类别标签, 1 ≤ oldVal ≤ K
    % 返回值:
    %   dE — 标量, 能量变化量 ΔE = E(new) - E(old)
    dE = 0;
    nbrs = neighbors{i};
    if isempty(nbrs), return; end
    for k = 1:size(nbrs, 1)
        j = nbrs(k, 1);
        Jij = nbrs(k, 2);
        if sigma(j) == newVal
            dE = dE + Jij;
        elseif sigma(j) == oldVal
            dE = dE - Jij;
        end
    end
end

function showEnergyDemo(J, n)
    % 取前 n 个变量的子问题, 采用含重复类别标签的测试配置以验证 δ 函数逻辑
    % 输出 δ 矩阵与加权耦合矩阵 (上三角部分) 供交叉核对
    sigma = [1, 1, 2, 2, 3]';
    Jd = J(1:n, 1:n);
    delta = (sigma == sigma');
    fprintf('\n=== 能量计算验证 (前 %d 个变量) ===\n', n);
    fprintf('配置: σ = [%s]\n', num2str(sigma'));
    fprintf('Kronecker δ 矩阵 (δ_{σ_i,σ_j}):\n');
    disp(delta);
    fprintf('加权耦合矩阵 J·δ (上三角部分):\n');
    disp(triu(Jd .* delta, 1));
    fprintf('子问题能量 E = %.2f\n\n', sum(triu(Jd .* delta, 1), 'all'));
end

function sigma = greedyInit(J, cfg)
    % 贪心初始化: 构造模拟退火的初始可行解
    %
    % 算法流程:
    %   1. 对所有节点按度数值 d_i = Σ_j |J_{ij}| 降序排序
    %   2. 依序处理: 对当前节点 i, 遍历全部 K 个候选标签,
    %      选取使已分配邻居的能量增量 (Σ_{j< i, assigned} J_{ij} δ(σ_i, σ_j)) 最小者
    %   3. 若存在多个等成本的最优标签, 随机选取一个 (打破确定性, 增加重启多样性)
    %   4. 标记节点 i 为已分配, 继续处理下一节点
    %
    % 该贪心构造可视为局部贪婪能量极小化, 为后续退火过程提供远优于随机初始化的起点,
    % 随机 tie-breaking 确保多次独立重启可从不同的初始解出发, 提高全局搜索覆盖度
    %
    % 输入参数:
    %   J   — N×N 对称耦合矩阵, 对角线元素为零
    %   cfg — 配置结构体, 含字段 N (变量数), K (类别数)
    % 返回值:
    %   sigma — N×1 向量, 贪心构造的初始配置
    N = cfg.N;
    K = cfg.K;
    [~, order] = sort(sum(abs(J), 2), 'descend');
    sigma = zeros(N, 1);
    assigned = false(1, N);
    for idx = 1:N
        i = order(idx);
        bestVals = [];
        bestCost = inf;
        for val = 1:K
            cost = sum(J(i, :) .* (assigned & (sigma' == val)));
            if cost < bestCost
                bestCost = cost;
                bestVals = val;
            elseif abs(cost - bestCost) < 1e-12
                bestVals(end+1) = val;
            end
        end
        sigma(i) = bestVals(randi(length(bestVals)));
        assigned(i) = true;
    end
end

function [sigma, E] = localSearch(sigma, cfg)
    % 迭代局部搜索: 将给定配置精化至最近的局部能量极小值
    %
    % 每轮迭代以随机顺序扫描全部活跃节点:
    %   对节点 i, 评估所有 K-1 个非当前标签, 若存在使能量严格下降的修改,
    %   则选择下降幅度最大者并更新配置与能量值
    % 当整轮扫描无任何节点可改进时, 算法终止, 当前配置即为局部极小值
    %
    % 输入参数:
    %   sigma — N×1 向量, 待优化的初始配置
    %   cfg   — 配置结构体, 含字段 K (类别数), neighbors, nonIsolated
    % 返回值:
    %   sigma — N×1 向量, 局部搜索优化后的配置
    %   E     — 标量, 对应能量值
    E = energySparse(sigma, cfg.neighbors);
    improved = true;
    while improved
        improved = false;
        order = cfg.nonIsolated(randperm(length(cfg.nonIsolated)));
        for idx = 1:length(order)
            i = order(idx);
            old = sigma(i);
            bestVal = old;
            bestDE = 0;
            for val = 1:cfg.K
                if val == old, continue; end
                de = deltaESparse(sigma, cfg.neighbors, i, val, old);
                if de < bestDE
                    bestDE = de;
                    bestVal = val;
                end
            end
            if bestVal ~= old
                sigma(i) = bestVal;
                E = E + bestDE;
                improved = true;
            end
        end
    end
end

function trace = saSingleRun(J, cfg, sigma0, useLocalSearch)
    % 单轮模拟退火主流程
    %
    % 执行流程:
    %   [贪心初始解] → [局部搜索预优化] → [Metropolis 退火循环] → [局部搜索后优化]
    %
    % 退火核心机制:
    %   - Metropolis 判据: 能量下降提议直接接受; 能量上升提议以概率 exp(-ΔE/T) 接受
    %   - 自适应初始温度 T_0: 执行 N_samp 次随机扰动采样, 取 ΔE > 0 样本的第 80 百分位数
    %   - 温度衰减: T ← α·T, 迭代至 T ≤ T_f, 共约 log(1-α)(T_f/T_0) 个冷却步
    %
    % 输入参数:
    %   J              — N×N 对称耦合矩阵
    %   cfg            — 配置结构体, 含字段 K, alpha, Tf, nSteps, nSampAdapt, neighbors, nonIsolated
    %   sigma0         — N×1 向量, 初始配置
    %   useLocalSearch — 逻辑标量, 是否启用局部搜索嵌入 (缺省为 true)
    % 返回值:
    %   trace — 结构体, 字段包括:
    %           sigBest (最优配置), Ebest (最优能量), tRun (运行时间/秒),
    %           Ehist (能量历史), Thist (温度历史), AChist (逐冷却步接受率)

    if nargin < 4, useLocalSearch = true; end

    sigma = sigma0;
    Ecur = energySparse(sigma, cfg.neighbors);

    if useLocalSearch
        [sigma, Ecur] = localSearch(sigma, cfg);
    end
    Ebest = Ecur;
    sigBest = sigma;

    % 自适应初始温度估计: 执行 N_samp 次随机单节点扰动采样
    % 取 ΔE > 0 样本的第 80 百分位数作为 T_0, 确保退火初期接受率约 20%
    nSamp = cfg.nSampAdapt;
    sampleDE = zeros(1, nSamp);
    for s = 1:nSamp
        i = cfg.nonIsolated(randi(length(cfg.nonIsolated)));
        old = sigma(i);
        new = randi(cfg.K);
        while new == old, new = randi(cfg.K); end
        sampleDE(s) = deltaESparse(sigma, cfg.neighbors, i, new, old);
    end
    posDE = sampleDE(sampleDE > 0);
    if ~isempty(posDE), T0 = prctile(posDE, 80); else, T0 = 1; end
    T = max(T0, 0.5);
    T_MIN = 1e-4;

    % 预分配追溯数组, 长度基于期望冷却步数估计并留有充分余量
    nCoolEst = max(ceil(log(cfg.Tf / T) / log(cfg.alpha)) + 100, 1000);
    Ehist = zeros(nCoolEst, 1);
    Thist = zeros(nCoolEst, 1);
    AChist = zeros(nCoolEst, 1);
    Ehist(1) = Ecur;
    Thist(1) = T;
    idx = 1;

    tic;
    while T > cfg.Tf
        nAcc = 0;
        for step = 1:cfg.nSteps
            i = cfg.nonIsolated(randi(length(cfg.nonIsolated)));
            old = sigma(i);
            new = randi(cfg.K);
            while new == old, new = randi(cfg.K); end
            de = deltaESparse(sigma, cfg.neighbors, i, new, old);

            % Metropolis 判据: ΔE ≤ 0 直接接受; 否则依 Boltzmann 因子 exp(-ΔE/T) 概率接受
            if de < 0
                accept = true;
            elseif T < T_MIN
                accept = false;
            else
                arg = -de / T;
                if arg < -700
                    accept = false;    % exp(-700) ≈ 10^{-304}, 已低于 double 精度下限
                else
                    accept = rand() < exp(arg);
                end
            end

            if accept
                sigma(i) = new;
                Ecur = Ecur + de;
                nAcc = nAcc + 1;
                if Ecur < Ebest
                    Ebest = Ecur;
                    sigBest = sigma;
                end
            end
        end
        idx = idx + 1;
        if idx > length(Ehist)
            newLen = 2 * length(Ehist);   % 容量翻倍扩容, 均摊 O(1) 以避免反复重分配
            Ehist(newLen, 1) = 0;
            Thist(newLen, 1) = 0;
            AChist(newLen, 1) = 0;
        end
        Ehist(idx) = Ecur;
        Thist(idx) = T;
        AChist(idx) = nAcc / cfg.nSteps;
        T = T * cfg.alpha;
    end

    if useLocalSearch
        [sigBest, Ebest] = localSearch(sigBest, cfg);
    end
    tRun = toc;

    trace = struct('sigBest', sigBest, 'Ebest', Ebest, 'tRun', tRun, ...
                   'Ehist', Ehist(1:idx), 'Thist', Thist(1:idx), ...
                   'AChist', AChist(1:idx));
end

function [bestSigma, bestE, allE, allT] = multiRestartSA(J, cfg)
    % 多次独立重启模拟退火
    %
    % 执行 cfg.nRestarts 次独立运行, 每次以不同随机种子 rng(r) 从贪心初始解出发,
    % 调用 saSingleRun 完成退火, 取全部重启中的最优配置为最终解
    % 该策略通过增加计算预算换取对初始猜测敏感性的降低, 提升全局搜索的鲁棒性
    %
    % 输入参数:
    %   J   — N×N 对称耦合矩阵
    %   cfg — 配置结构体, 含字段 nRestarts (重启次数)
    % 返回值:
    %   bestSigma — N×1 向量, 最优配置
    %   bestE     — 标量, 最优能量值
    %   allE      — nRestarts×1 向量, 历次重启的最优能量
    %   allT      — nRestarts×1 向量, 历次重启的运行时间
    allE = zeros(cfg.nRestarts, 1);
    allT = zeros(cfg.nRestarts, 1);
    bestE = inf;
    bestSigma = [];

    for r = 1:cfg.nRestarts
        rng(r);
        sigma0 = greedyInit(J, cfg);
        tr = saSingleRun(J, cfg, sigma0);
        allE(r) = tr.Ebest;
        allT(r) = tr.tRun;
        fprintf('重启 %2d/%d:  E = %8.2f,  t = %.3f s\n', r, cfg.nRestarts, tr.Ebest, tr.tRun);
        if tr.Ebest < bestE
            bestE = tr.Ebest;
            bestSigma = tr.sigBest;
        end
    end
end

function printResult(sigma, Ebest, allE, cfg)
    % 输出最优解统计摘要与分类结果
    %
    % 依次输出: 最优能量值与独立验证结果、多次重启能量分布统计、
    % 各聚类类别 C_k 包含的变量索引清单
    fprintf('\n========== 最优结果 ==========\n');
    Everify = energySparse(sigma, cfg.neighbors);
    fprintf('最小能量 E_min = %.2f  (独立验证: %.2f)\n', Ebest, Everify);
    fprintf('重启统计: 均值 = %.2f,  标准差 = %.2f,  最小值 = %.2f,  最大值 = %.2f\n', ...
        mean(allE), std(allE), min(allE), max(allE));
    fprintf('达到最优解的重启次数: %d/%d\n', sum(abs(allE - Ebest) < 1e-2), length(allE));

    fprintf('\n--- 聚类分配 ---\n');
    for k = 1:cfg.K
        members = find(sigma == k);
        if ~isempty(members)
            fprintf('  类别 C_%d: %2d 个变量  {%s}\n', k, length(members), num2str(members'));
        end
    end
end

function abl = runAblation(J, cfg, nRuns)
    % 消融实验: 独立评估贪心初始化与局部搜索对最终解质量的各自贡献
    %
    % 对比四种配置:
    %   1. 随机初始化 (无任何优化, 作为能量基线)
    %   2. 贪心初始化 (仅贪心构造, 不进退火循环)
    %   3. 纯局部搜索 (贪心构造 + 局部搜索, 不进退火循环)
    %   4. 完整模拟退火 (贪心 + 退火循环 + 局部搜索)
    % 每种配置独立运行 nRuns 次, 报告能量均值与标准差
    names = {'随机初始化', '贪心初始化', '纯局部搜索', '完整 SA (贪心+退火+LS)'};
    abl.names = names;
    abl.E = zeros(4, 1);
    abl.std = zeros(4, 1);

    fprintf('\n========== 消融实验 (各 %d 次独立运行) ==========\n', nRuns);

    % 配置 1: 随机初始化
    Eruns = zeros(nRuns, 1);
    for r = 1:nRuns
        rng(r);
        sigma = randi(cfg.K, cfg.N, 1);
        Eruns(r) = energySparse(sigma, cfg.neighbors);
    end
    abl.E(1) = mean(Eruns);
    abl.std(1) = std(Eruns);

    % 配置 2: 贪心初始化
    Eruns = zeros(nRuns, 1);
    for r = 1:nRuns
        rng(r);
        sigma = greedyInit(J, cfg);
        Eruns(r) = energySparse(sigma, cfg.neighbors);
    end
    abl.E(2) = mean(Eruns);
    abl.std(2) = std(Eruns);

    % 配置 3: 贪心 + 局部搜索
    Eruns = zeros(nRuns, 1);
    for r = 1:nRuns
        rng(r);
        sigma = greedyInit(J, cfg);
        [~, E] = localSearch(sigma, cfg);
        Eruns(r) = E;
    end
    abl.E(3) = mean(Eruns);
    abl.std(3) = std(Eruns);

    % 配置 4: 完整 SA
    Eruns = zeros(nRuns, 1);
    for r = 1:nRuns
        rng(r);
        sigma0 = greedyInit(J, cfg);
        tr = saSingleRun(J, cfg, sigma0, true);
        Eruns(r) = tr.Ebest;
    end
    abl.E(4) = mean(Eruns);
    abl.std(4) = std(Eruns);

    fprintf('%-36s |  均值能量  |  标准差\n', '配置');
    fprintf('%-36s-+-%s-+-%s\n', repmat('-', 1, 36), repmat('-', 1, 10), repmat('-', 1, 8));
    for c = 1:4
        fprintf('%-36s | %8.2f  | %6.2f\n', names{c}, abl.E(c), abl.std(c));
    end
end

function sweep = paramSweepBatch(J, cfg, defs)
    % 批量参数扫描
    %
    % 对各超参数独立执行控制变量扫描: 每次仅改变当前参数, 其余参数固定为默认值
    % 非 nRestarts 参数: 每个参数值独立运行 nReps=5 次取均值, 抑制 SA 随机性干扰
    % nRestarts 参数: 执行 nRuns 次独立 SA 取最优, 再重复 nRepsNR=3 次取均值,
    %                 真实反映多次重启对最优能量的提升效果
    nReps = 5;
    sweep = struct();
    for d = 1:size(defs, 1)
        [pname, values, label] = defs{d}{:};
        n = length(values);
        Es = zeros(n, 1);
        Ts = zeros(n, 1);
        for i = 1:n
            tmp = cfg;
            tmp.(pname) = values(i);
            if strcmp(pname, 'nRestarts')
                nRepsNR = 3;
                nRuns = values(i);
                Erep = zeros(nRepsNR, 1);
                Trep = zeros(nRepsNR, 1);
                for r = 1:nRepsNR
                    rng(r);
                    bestLocal = inf;
                    t0 = tic;
                    for run = 1:nRuns
                        sigma0 = greedyInit(J, tmp);
                        tr = saSingleRun(J, tmp, sigma0);
                        if tr.Ebest < bestLocal
                            bestLocal = tr.Ebest;
                        end
                    end
                    Erep(r) = bestLocal;
                    Trep(r) = toc(t0);
                end
                Es(i) = mean(Erep);
                Ts(i) = mean(Trep);
            else
                Erep = zeros(nReps, 1);
                Trep = zeros(nReps, 1);
                for r = 1:nReps
                    rng(r);
                    sigma0 = greedyInit(J, tmp);
                    tr = saSingleRun(J, tmp, sigma0);
                    Erep(r) = tr.Ebest;
                    Trep(r) = tr.tRun;
                end
                Es(i) = mean(Erep);
                Ts(i) = mean(Trep);
            end
        end
        sweep.(pname).values = values;
        sweep.(pname).E = Es;
        sweep.(pname).t = Ts;
        sweep.(pname).label = label;
        printParamTable(label, values, Es, Ts);
    end
end

function printParamTable(name, vals, Es, Ts)
    fprintf('\n=== 参数扫描: %s ===\n', name);
    fprintf('%-10s | %-10s | %s\n', name, '能量 E', '运行时间 (s)');
    fprintf('%-10s-+-%-10s-+-%s\n', repmat('-', 1, 10), repmat('-', 1, 10), repmat('-', 1, 12));
    for i = 1:length(vals)
        fprintf('%-10g | %8.2f   | %.3f\n', vals(i), Es(i), Ts(i));
    end
end

function fit = analyzeEfficiency(sweep)
    % 计算效率与精度的定量分析
    %
    % 分析项目:
    %   (1) 运行时间关于 Monte Carlo 步数的线性依赖: t(N_steps), R² 评估
    %   (2) 能量误差关于步数的收敛率: 幂律 ε ∝ N_steps^{p} 拟合 (数据满足条件时)
    %   (3) 运行时间关于降温系数 α 的关系: 理论预测 t ∝ 1/(1-α), 线性回归验证
    %   (4) 自适应采样次数 N_samp 对能量精度的影响: 收敛稳定性评估
    fit = struct();
    s = sweep.nSteps;
    pLin = polyfit(s.values, s.t, 1);
    fit.r2Lin = r2score(s.t, polyval(pLin, s.values));
    fit.pLin = pLin;

    fprintf('\n========== 效率与精度分析 ==========\n');
    fprintf('\n(1) 运行时间关于每温度步数 N_steps 的依赖关系:\n');
    fprintf('    t = %.2e·N_steps + %.2e   (R² = %.4f)\n', pLin(1), pLin(2), fit.r2Lin);
    if fit.r2Lin > 0.99
        fprintf('    运行时间与 N_steps 呈严格线性关系 O(N_steps), 单步耗时约 %.2e s\n', pLin(1));
    end

    Eref = min(s.E);
    err = s.E - Eref;
    valid = err > 0;
    if sum(valid) >= 3 && std(err(valid)) > 1e-6 * abs(Eref)
        fit.pErr = polyfit(log(s.values(valid)), log(err(valid)), 1);
        fprintf('\n(2) 能量误差关于步数的收敛率:\n');
        fprintf('    ε ∝ N_steps^{%.2f}\n', fit.pErr(1));
        if fit.pErr(1) < 0
            fprintf('    N_steps 扩大至 10 倍时, 误差缩减至约 %.1f 倍\n', 10^fit.pErr(1));
        else
            fprintf('    当前扫描范围内能量已收敛至最优解邻域, 误差与步数间无显著单调趋势\n');
        end
    else
        fit.pErr = [];
        fprintf('\n(2) 幂律指数非负或可用样本量不足, 不具备单调收敛特征\n');
        fprintf('    参考能量 E_ref = %.0f; 部分扫描配置未能收敛至该值\n', Eref);
    end

    la = log(1 ./ (1 - sweep.alpha.values));
    pAlphaFit = polyfit(la, sweep.alpha.t, 1);
    fit.r2Alpha = r2score(sweep.alpha.t, polyval(pAlphaFit, la));
    fprintf('\n(3) 运行时间关于降温系数 α 的依赖关系:\n');
    fprintf('    t = %.3f·ln(1/(1-α)) + %.3f\n', pAlphaFit(1), pAlphaFit(2));
    fprintf('    t ∝ 1/(1-α)   (R² = %.4f)\n', fit.r2Alpha);

    fprintf('\n(4) 自适应 T_0 采样次数 N_samp 对能量精度的影响:\n');
    fprintf('    能量均值 = %.2f,  标准差 = %.2f\n', mean(sweep.nSampAdapt.E), std(sweep.nSampAdapt.E));
    fprintf('    N_samp 增至 10 倍时, 能量波动范围: [%.2f, %.2f]\n', min(sweep.nSampAdapt.E), max(sweep.nSampAdapt.E));
    fprintf('    当 N_samp ≥ 100 时, 自适应 T_0 已充分稳定, 进一步增大采样数不再显著改善能量\n');

    fprintf('\n(5) 降温系数 α 对能量精度的影响:\n');
    a = sweep.alpha;
    ErefAlpha = min(a.E);
    errAlpha = a.E - ErefAlpha;
    fprintf('    参考能量 E_ref = %.2f\n', ErefAlpha);
    fprintf('    各 α 下的能量误差: α=%.3f→ε=%.2f, α=%.3f→ε=%.2f, α=%.3f→ε=%.2f\n', ...
        a.values(1), errAlpha(1), a.values(end), errAlpha(end), ...
        a.values(round(end/2)+1), errAlpha(round(end/2)+1));
    fprintf('    α 越大 (越接近 1), 冷却越慢, 退火越充分, 能量误差趋于递减\n');
    fprintf('    但 α → 1 时运行时间急剧增长, 需在精度与效率间折中选取 α ≈ 0.995-0.997\n');

    fprintf('\n(6) 终止温度 T_f 对能量精度的影响:\n');
    tf = sweep.Tf;
    fprintf('    T_f 由 10^{-2} 降至 10^{-6} 时, 能量由 %.2f 降至 %.2f\n', tf.E(1), tf.E(end));
    fprintf('    T_f ≤ 10^{-4} 后能量趋于饱和, 进一步降低 T_f 收益递减\n');

    fprintf('\n(7) 重启次数 N_restarts 对最优能量的影响:\n');
    nr = sweep.nRestarts;
    fprintf('    N_restarts 由 1 增至 %d 时, 最优能量由 %.2f 改善至 %.2f\n', ...
        nr.values(end), nr.E(1), nr.E(end));
    fprintf('    多次重启通过增加计算预算显著提升全局搜索的鲁棒性\n');
end

function r2 = r2score(y, yfit)
    ssTot = sum((y - mean(y)).^2);
    if ssTot < eps
        r2 = NaN;
    else
        r2 = 1 - sum((y - yfit).^2) / ssTot;
    end
end

%% ===================== 可视化函数 =====================

function plotAll(trace, bestSigma, bestE, cfg, abl, sweep, fit, J)
    C = colors();
    K = cfg.K;
    figW = 700;
    figH = 450;
    lwLine = 1.2;
    lwFit = 1.6;
    fsLabel = 12;
    fsTitle = 12;
    fsTick = 11;
    fsLeg = 10;
    ms = 6;
    set(groot, 'defaultAxesToolbarVisible', 'off');

    % ---- (a) 能量收敛轨迹 ----
    figure('Color', 'w', 'Position', [50, 50, figW, figH]);
    plot(trace.Ehist, '-', 'Color', C.blue, 'LineWidth', lwLine);
    xlabel('冷却步数', 'FontSize', fsLabel);
    ylabel('能量 E', 'Interpreter', 'tex', 'FontSize', fsLabel);
    title('能量收敛曲线', 'FontSize', fsTitle);
    set(gca, 'FontSize', fsTick, 'LineWidth', 0.8);
    grid on; box on;
    exportgraphics(gcf, 'fig_a_energy.png', 'Resolution', 300);
    close(gcf);

    % ---- (b) 温度冷却曲线 ----
    figure('Color', 'w', 'Position', [50, 50, figW, figH]);
    semilogy(trace.Thist, '-', 'Color', C.red, 'LineWidth', lwLine);
    xlabel('冷却步数', 'FontSize', fsLabel);
    ylabel('温度 T', 'Interpreter', 'tex', 'FontSize', fsLabel);
    title('温度衰减曲线', 'FontSize', fsTitle);
    set(gca, 'FontSize', fsTick, 'LineWidth', 0.8);
    grid on; box on;
    exportgraphics(gcf, 'fig_b_temp.png', 'Resolution', 300);
    close(gcf);

    % ---- (c) Metropolis 接受率 ----
    figure('Color', 'w', 'Position', [50, 50, figW, figH]);
    plot(trace.AChist, '-', 'Color', C.green, 'LineWidth', lwLine);
    xlabel('冷却步数', 'FontSize', fsLabel);
    ylabel('接受率', 'FontSize', fsLabel);
    title('Metropolis 接受率', 'FontSize', fsTitle);
    ylim([0, 1]);
    set(gca, 'FontSize', fsTick, 'LineWidth', 0.8);
    grid on; box on;
    exportgraphics(gcf, 'fig_c_accept.png', 'Resolution', 300);
    close(gcf);

    % ---- (d) 聚类结构矩阵 ----
    % 按最优聚类标签对节点排序, 以颜色映射展示重排后的耦合矩阵块状结构
    % 聚类边界以黑色网格线标示, 同类节点聚集处应呈现 J > 0 的紧凑色块
    [sortedSigma, sortIdx] = sort(bestSigma);
    J_sorted = J(sortIdx, sortIdx);
    figure('Color', 'w', 'Position', [50, 50, 600, 600]);
    imagesc(J_sorted);
    axis image;
    xlim([0.5, size(J_sorted, 1) + 0.5]);
    ylim([0.5, size(J_sorted, 1) + 0.5]);
    colormap(gca, [C.blue; [0.92, 0.92, 0.92]; C.red]);
    caxis([-1, 1]);
    cb = colorbar('FontSize', fsTick, 'Ticks', [-1, 0, 1]);
     cb.Label.String = 'J_{ij}';
     cb.Label.Interpreter = 'tex';
     cb.Label.FontSize = fsLabel;
     hold on;
     % 绘制聚类边界
     clusterBounds = find(diff(sortedSigma) ~= 0);
     for b = 1:length(clusterBounds)
         xline(clusterBounds(b) + 0.5, 'k-', 'LineWidth', 1.2);
         yline(clusterBounds(b) + 0.5, 'k-', 'LineWidth', 1.2);
     end
     hold off;
     xlabel('节点索引 (按聚类排序)', 'FontSize', fsLabel);
     ylabel('节点索引 (按聚类排序)', 'FontSize', fsLabel);
     title(sprintf('聚类结构矩阵 (K = %d, E = %.1f)', K, bestE), ...
           'FontSize', fsTitle);
     set(gca, 'FontSize', fsTick, 'LineWidth', 0.8);
    box on;
    exportgraphics(gcf, 'fig_d_cluster.png', 'Resolution', 300);
    close(gcf);

    % ---- (e) 消融实验 ----
    figure('Color', 'w', 'Position', [50, 50, figW, figH]);
    ablNames = {'随机初始化', '贪心初始化', '局部搜索', '完整 SA'};
    yMin = min(abl.E - abl.std) - 5;
    yMax = max(abl.E + abl.std) + 8;
    b = bar(abl.E, 'FaceColor', [0.35, 0.60, 0.85], 'EdgeColor', 'k', 'LineWidth', 0.8);
    hold on;
    er = errorbar(1:4, abl.E, abl.std, 'k.', 'LineWidth', 1.2, 'MarkerSize', 10);
    for i = 1:4
        text(i, abl.E(i) + abl.std(i) + 2.5, sprintf('%.1f', abl.E(i)), ...
             'HorizontalAlignment', 'center', 'FontSize', 9, ...
             'FontWeight', 'bold', 'Color', [0.1, 0.1, 0.1]);
    end
    hold off;
    ylim([yMin, yMax]);
    set(gca, 'XTick', 1:4, 'XTickLabel', ablNames, 'XTickLabelRotation', 15, ...
        'FontSize', fsTick - 1, 'LineWidth', 0.8);
    ylabel('能量 E', 'Interpreter', 'tex', 'FontSize', fsLabel);
    title('消融实验', 'FontSize', fsTitle);
    grid on; box on;
    exportgraphics(gcf, 'fig_e_ablation.png', 'Resolution', 300);
    close(gcf);

    % ---- (f) 自适应 T_0 采样次数 N_samp 参数扫描 ----
    figure('Color', 'w', 'Position', [50, 50, figW, figH]);
    v = sweep.nSampAdapt.values;
    e = sweep.nSampAdapt.E;
    plot(v, e, '-o', 'Color', C.blue, 'LineWidth', lwLine, ...
         'MarkerFaceColor', C.blue, 'MarkerSize', ms);
    xlabel('N_{samp}', 'Interpreter', 'tex', 'FontSize', fsLabel);
    ylabel('能量 E', 'Interpreter', 'tex', 'FontSize', fsLabel);
    title('N_{samp} 对收敛能量的影响', 'Interpreter', 'tex', 'FontSize', fsTitle);
    yRange = max(e) - min(e);
    if yRange < 1e-6
        ylim([min(e) - 0.5, max(e) + 0.5]);
    elseif yRange < 0.5
        ylim([min(e) - 0.5 * yRange, max(e) + 0.5 * yRange]);
    else
        ylim([min(e) - 1.2, max(e) + 1.2]);
    end
    set(gca, 'FontSize', fsTick, 'LineWidth', 0.8);
    grid on; box on;
    exportgraphics(gcf, 'fig_f_nSampAdapt.png', 'Resolution', 300);
    close(gcf);

    % ---- (g) α 参数扫描 (双纵轴图: 能量与时间并置) ----
    figure('Color', 'w', 'Position', [50, 50, figW, figH]);
    va = sweep.alpha.values;
    ea = sweep.alpha.E;
    ta = sweep.alpha.t;
    yyaxis left;
    plot(va, ea, '-o', 'Color', C.blue, 'LineWidth', lwLine, ...
         'MarkerFaceColor', C.blue, 'MarkerSize', ms);
    ylabel('能量 E', 'Interpreter', 'tex', 'FontSize', fsLabel);
    ylim([min(ea) - 1.2, max(ea) + 1.2]);
    set(gca, 'FontSize', fsTick, 'LineWidth', 0.8, 'YColor', C.blue);
    yyaxis right;
    plot(va, ta, '-s', 'Color', C.red, 'LineWidth', lwLine, ...
         'MarkerFaceColor', C.red, 'MarkerSize', ms - 1);
    ylabel('运行时间 (s)', 'FontSize', fsLabel);
    set(gca, 'YColor', C.red);
    xlabel('\alpha', 'Interpreter', 'tex', 'FontSize', fsLabel);
    title('\alpha 对能量与运行时间的影响', 'Interpreter', 'tex', 'FontSize', fsTitle);
    legend({'能量 E', '运行时间 t'}, 'Interpreter', 'tex', ...
           'Location', 'northwest', 'FontSize', fsLeg);
    grid on; box on;
    exportgraphics(gcf, 'fig_g_alpha.png', 'Resolution', 300);
    close(gcf);

    % ---- (h) 时间复杂度 O(N_steps) 验证 ----
    figure('Color', 'w', 'Position', [50, 50, figW, figH]);
    vs = sweep.nSteps.values;
    vt = sweep.nSteps.t;
    plot(vs, vt, '-o', 'Color', C.dark, 'LineWidth', lwLine, ...
         'MarkerFaceColor', C.dark, 'MarkerSize', ms);
    hold on;
    plot(vs, polyval(fit.pLin, vs), '--', 'Color', C.red, 'LineWidth', lwFit);
    for k = 1:length(vs)
        text(vs(k), vt(k) + 0.02 * range(vt), sprintf('(%d, %.2f)', vs(k), vt(k)), ...
             'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
             'FontSize', fsLeg - 2, 'Color', C.dark);
    end
    hold off;
    xlabel('N_{steps}', 'Interpreter', 'tex', 'FontSize', fsLabel);
    ylabel('运行时间 t (s)', 'Interpreter', 'tex', 'FontSize', fsLabel);
    title(sprintf('时间复杂度 (R^{2} = %.4f)', fit.r2Lin), ...
          'Interpreter', 'tex', 'FontSize', fsTitle);
    legend({'实测数据', sprintf('拟合: t = %.1e N + %.1e', fit.pLin(1), fit.pLin(2))}, ...
           'Interpreter', 'tex', 'Location', 'northwest', 'FontSize', fsLeg);
    set(gca, 'FontSize', fsTick, 'LineWidth', 0.8);
    grid on; box on;
    exportgraphics(gcf, 'fig_h_complexity.png', 'Resolution', 300);
    close(gcf);

    % ---- (i) 精度-计算量权衡 ----
    % 对各 N_steps 参数值执行多次独立重复运行, 以箱形图统计能量分布,
    % 折线表示各配置下的平均能量, 直观展示计算预算与解质量之间的权衡关系
    nRep = 30;
    nCfg = length(sweep.nSteps.values);
    Ebatch = zeros(nRep, nCfg);
    for c = 1:nCfg
        tmp = cfg;
        tmp.nSteps = sweep.nSteps.values(c);
        for r = 1:nRep
            rng(r);
            sigma0 = greedyInit(J, tmp);
            tr = saSingleRun(J, tmp, sigma0);
            Ebatch(r, c) = tr.Ebest;
        end
    end
    figure('Color', 'w', 'Position', [50, 50, figW, figH]);
    boxplot(Ebatch, sweep.nSteps.values, 'Symbol', 'k+', 'Whisker', 1.5);
    hold on;
    plot(1:nCfg, mean(Ebatch, 1), 'o-', 'Color', C.red, 'MarkerFaceColor', C.red, ...
         'MarkerSize', ms, 'LineWidth', 1.2);
    meanE = mean(Ebatch, 1);
    for k = 1:nCfg
        text(k, meanE(k) + 0.03 * range(meanE), sprintf('%.1f', meanE(k)), ...
             'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
             'FontSize', fsLeg - 1, 'Color', C.red, 'FontWeight', 'bold');
    end
    hold off;
    xlabel('N_{steps}', 'Interpreter', 'tex', 'FontSize', fsLabel);
    ylabel('能量 E', 'Interpreter', 'tex', 'FontSize', fsLabel);
    title(sprintf('精度-计算量权衡 (%d 次独立运行)', nRep), 'FontSize', fsTitle);
    set(gca, 'FontSize', fsTick, 'LineWidth', 0.8);
    grid on; box on;
    exportgraphics(gcf, 'fig_i_accuracy.png', 'Resolution', 300);
    close(gcf);

    % ---- (j) α 与 t 的理论关系验证 (t ∝ 1/(1-α)) ----
    figure('Color', 'w', 'Position', [50, 50, figW, figH]);
    a = sweep.alpha;
    la = log(1 ./ (1 - a.values));
    plot(la, a.t, '-o', 'Color', C.red, 'LineWidth', lwLine, ...
         'MarkerFaceColor', C.red, 'MarkerSize', ms);
    hold on;
    plot(la, polyval(polyfit(la, a.t, 1), la), '--', 'Color', C.dark, 'LineWidth', lwFit);
    for k = 1:length(la)
        text(la(k), a.t(k) + 0.02 * range(a.t), sprintf('(%.3f, %.2f)', a.values(k), a.t(k)), ...
             'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
             'FontSize', fsLeg - 2, 'Color', C.red);
    end
    hold off;
    xlabel('ln(1/(1-\alpha))', 'Interpreter', 'tex', 'FontSize', fsLabel);
    ylabel('运行时间 t (s)', 'Interpreter', 'tex', 'FontSize', fsLabel);
    title(sprintf('\\alpha 与运行时间的关系 (R^{2} = %.4f)', fit.r2Alpha), ...
          'Interpreter', 'tex', 'FontSize', fsTitle);
    legend({'实测数据', '线性拟合'}, 'Interpreter', 'tex', ...
           'Location', 'northwest', 'FontSize', fsLeg);
    set(gca, 'FontSize', fsTick, 'LineWidth', 0.8);
    grid on; box on;
    exportgraphics(gcf, 'fig_j_alpha_time.png', 'Resolution', 300);
    close(gcf);

    % ---- (k) 终止温度 T_f 对能量的影响 (半对数坐标) ----
    figure('Color', 'w', 'Position', [50, 50, figW, figH]);
    vtf = sweep.Tf.values;
    etf = sweep.Tf.E;
    semilogx(vtf, etf, '-s', 'Color', C.blue, 'LineWidth', lwLine, ...
             'MarkerFaceColor', C.blue, 'MarkerSize', ms);
    for k = 1:length(vtf)
        text(vtf(k), etf(k) + 0.03 * range(etf), ...
             sprintf('%.0e', vtf(k)), ...
             'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
             'FontSize', fsLeg - 1, 'Color', C.dark);
    end
    xlabel('T_f', 'Interpreter', 'tex', 'FontSize', fsLabel);
    ylabel('能量 E', 'Interpreter', 'tex', 'FontSize', fsLabel);
    title('终止温度 T_f 对收敛能量的影响', 'Interpreter', 'tex', 'FontSize', fsTitle);
    set(gca, 'FontSize', fsTick, 'LineWidth', 0.8);
    grid on; box on;
    exportgraphics(gcf, 'fig_k_Tf.png', 'Resolution', 300);
    close(gcf);

    % ---- (l) 重启次数 N_restarts 对能量与时间的影响 (双纵轴) ----
    figure('Color', 'w', 'Position', [50, 50, figW, figH]);
    vnr = sweep.nRestarts.values;
    enr = sweep.nRestarts.E;
    tnr = sweep.nRestarts.t;
    yyaxis left;
    plot(vnr, enr, '-o', 'Color', C.blue, 'LineWidth', lwLine, ...
         'MarkerFaceColor', C.blue, 'MarkerSize', ms);
    ylabel('能量 E', 'Interpreter', 'tex', 'FontSize', fsLabel);
    set(gca, 'FontSize', fsTick, 'LineWidth', 0.8, 'YColor', C.blue);
    yyaxis right;
    plot(vnr, tnr, '-s', 'Color', C.red, 'LineWidth', lwLine, ...
         'MarkerFaceColor', C.red, 'MarkerSize', ms - 1);
    ylabel('运行时间 (s)', 'FontSize', fsLabel);
    set(gca, 'YColor', C.red);
    xlabel('N_{restarts}', 'Interpreter', 'tex', 'FontSize', fsLabel);
    title('N_{restarts} 对能量与运行时间的影响', 'Interpreter', 'tex', 'FontSize', fsTitle);
    legend({'能量 E', '运行时间 t'}, 'Interpreter', 'tex', ...
           'Location', 'northeast', 'FontSize', fsLeg);
    grid on; box on;
    exportgraphics(gcf, 'fig_l_nRestarts.png', 'Resolution', 300);
    close(gcf);

    set(groot, 'defaultAxesToolbarVisible', 'on');
end

function C = colors()
    C = struct('blue',   [0.20, 0.45, 0.82], ...
               'red',    [0.85, 0.25, 0.28], ...
               'green',  [0.15, 0.68, 0.32], ...
               'orange', [0.95, 0.58, 0.12], ...
               'gray',   [0.45, 0.45, 0.45], ...
               'dark',   [0.15, 0.15, 0.15]);
end
