% 测试 SamplingCantileverMag.m 的独立运行脚本
clear; clc;

% 1. 定义全局变量 Nloadcase
% 因为你要在右上角和右下角分别施加两个独立载荷，所以这里设为 2
global Nloadcase;
Nloadcase = 2;

% 2. 设定载荷幅值的均值和标准差
% 假设基准载荷的均值为 1.0，标准差为 0.2 (代表 20% 的波动幅度)
magMean = 1.0;
magStd = 0.2;

disp('正在执行一千万次蒙特卡洛抽样并计算统计矩，这可能需要十几秒时间...');
tic; % 开始计时

% 3. 调用抽样函数
[ximat, ximat4] = SamplingCantileverMag(magMean, magStd);

toc; % 结束计时并打印耗时

% 4. 打印检查结果
disp('--------------------------------------------------');
disp('二阶矩矩阵 ximat:');
disp('(您可以观察对角线元素，并检查非对角线元素是否符合你在原脚本里设置的 iicase 相关性)');
disp(ximat);

disp('--------------------------------------------------');
disp('四阶矩矩阵 ximat4 维度检查:');
disp(size(ximat4)); % 预期应该输出 [2 2 2 2]