function plot_trace(matFile)
%PLOT_TRACE  Behavior proportions, region sizes and subspace sizes of one RACE run
%   plot_trace('Results/default/Data/RACE/RACE_MW11_M2_D15_1.mat')
%
%   Columns of metric.trace (recorded every 5 generations):
%    1 FE | 2-4 pi^f, pi^c, pi^d | 5-7 |R^F|, |R^B|, |R^I| of P_t |
%    8-11 |V^b|, |V^c|, |V^o|, |V^e| | 12-14 |S^f|, |S^c|, |S^d| |
%    15 rho_t | 16 sigma_t | 17 normalized diversity | 18 |C*_t| | 19 epsilon_t

    data = load(matFile,'metric');
    tr   = data.metric.trace;
    [~,name] = fileparts(matFile);
    figure('Name',name,'Color','w');
    subplot(1,3,1);
    plot(tr(:,1),tr(:,2:4),'LineWidth',1.5);
    xlabel('FE'); ylabel('\pi^b_t'); legend({'\pi^f','\pi^c','\pi^d'},'Location','best');
    title('Behavior proportions'); grid on;
    subplot(1,3,2);
    area(tr(:,1),tr(:,5:7));
    xlabel('FE'); ylabel('Number of solutions'); legend({'R^F','R^B','R^I'},'Location','best');
    title('Regions of P_t'); grid on;
    subplot(1,3,3);
    plot(tr(:,1),tr(:,8:11),'LineWidth',1.5);
    xlabel('FE'); ylabel('Number of variables'); legend({'V^b','V^c','V^o','V^e'},'Location','best');
    title('Variable subspaces'); grid on;
end
