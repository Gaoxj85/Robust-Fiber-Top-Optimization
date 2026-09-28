function [D0, D_void] = init_material()
    % INIT_MATERIAL 初始化材料的弹性常数矩阵
    
    % 1. 实体材料的初始正交各向异性参数 (未旋转前, theta=0)
    D11 = 2.0;
    D12 = 0.3;
    D22 = 1.0;
    D33 = 0.25;

    % 平面应力状态下的弹性本构矩阵 D0
    D0 = [D11, D12, 0;
          D12, D22, 0;
          0,   0,   D33];

    % 2. 空洞区域材料 (极小刚度)
    E_void = 1e-9;
    nu_void = 0.3;
    % 各向同性弱材料本构矩阵
    D_void = (E_void / (1 - nu_void^2)) * ...
             [1,       nu_void, 0;
              nu_void, 1,       0;
              0,       0,       (1-nu_void)/2];
end