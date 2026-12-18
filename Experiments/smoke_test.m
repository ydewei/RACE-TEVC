%SMOKE_TEST  Quick check of RACE and its ablation variants (about 15-25 min).
%   Put this folder inside the PlatEMO root (PlatEMO/Experiments) and run
%   >> smoke_test
%   It checks that every class runs without error, that exactly maxFE
%   evaluations are used, and prints IGD+/HV/runtime next to CCMO as a
%   familiar reference. Please send the printed table back.

clear; clc;
here = fileparts(mfilename('fullpath'));
addpath(genpath(fileparts(here)));

probs = {@MW1,@MW3,@MW11,@LIRCMOP2,@LIRCMOP7,@DASCMOP1,@C1_DTLZ1,@DC2_DTLZ3,@RWMOP3,@RWMOP40};
GA    = [cell(1,13),{2}];                 % parameter cell selecting operator = 2 (GA)
algs  = {{@RACE,{},'RACE'},{@RACE,GA,'RACE(GA)'},{@RACE_woSAS,{},'RACE_woSAS'}, ...
         {@RACE_woMCR,{},'RACE_woMCR'},{@RACE_woRGVS,{},'RACE_woRGVS'}, ...
         {@RACE_woBf,{},'RACE_woBf'},{@RACE_woBc,{},'RACE_woBc'},{@RACE_woBd,{},'RACE_woBd'}, ...
         {@RACE_Pearson,{},'RACE_Pearson'},{@RACE_MI,{},'RACE_MI'},{@RACE_RandSub,{},'RACE_RandSub'}, ...
         {@RACE_noRev,{},'RACE_noRev'},{@RACE_noGuide,{},'RACE_noGuide'},{@RACE_fixCR,{},'RACE_fixCR'}, ...
         {@CCMO,{},'CCMO'}};
N     = 100;
maxFE = 2e4;

fprintf('%-10s %-12s %12s %12s %10s %8s %s\n','Problem','Algorithm','IGD+','HV','Time(s)','FE','Status');
nErr = 0;
lastRACE = [];
for p = 1 : numel(probs)
    for a = 1 : numel(algs)
        name = algs{a}{3};
        try
            rng(1,'twister');
            Pro = probs{p}('N',N,'maxFE',maxFE);
            Alg = algs{a}{1}('parameter',algs{a}{2},'save',1,'outputFcn',@NoOutput);
            tic; Alg.Solve(Pro); t = toc;
            P   = Alg.result{end,2};
            igd = Pro.CalMetric('IGDp',P);
            hv  = Pro.CalMetric('HV',P);
            if Pro.FE ~= maxFE
                status = sprintf('FE mismatch (%d)',Pro.FE);
            else
                status = 'ok';
            end
            fprintf('%-10s %-12s %12.4e %12.4e %10.2f %8d %s\n',class(Pro),name,igd,hv,t,Pro.FE,status);
            if strcmp(name,'RACE')
                lastRACE = Alg;
            end
        catch err
            nErr = nErr + 1;
            where = '';
            if ~isempty(err.stack)
                where = sprintf('%s line %d',err.stack(1).name,err.stack(1).line);
            end
            fprintf('%-10s %-12s ERROR: %s (%s)\n',func2str(probs{p}),name,err.message,where);
        end
    end
    fprintf('\n');
end

%% Behavior proportions recorded by RACE on the last problem
if ~isempty(lastRACE) && isfield(lastRACE.metric,'trace') && ~isempty(lastRACE.metric.trace)
    tr = lastRACE.metric.trace;
    fprintf('Trace of RACE (columns: FE, pi_f, pi_c, pi_d, |R^F|, |R^B|, |R^I|):\n');
    disp(tr(round(linspace(1,size(tr,1),min(8,size(tr,1)))),1:7));
end
fprintf('Smoke test finished with %d error(s).\n',nErr);

function NoOutput(~,~)
end
