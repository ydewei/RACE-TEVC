function T = run_Fmin_study(varargin)
%RUN_FMIN_STUDY  Effect of the minimum perturbation factor F_min (Reviewer 2, comment 4)
%
%   T = run_Fmin_study            % F_min in {0.5, 0.75, 1.0}, F_max = 1
%   T = run_Fmin_study('runs',10,'parallel',true)
%
%   Runs RACE with all parameters at their default values except F_min
%   (12th parameter of RACE) on the ten problems of the sensitivity study
%   (Section IV-G), N = 100, FE_max = 100,000, ten runs per setting with
%   seeds rng(r,'twister'), r = 1..runs. The indicators are computed by
%   PlatEMO on the reported output of RACE (the archive), exactly as in the
%   main experiments. Results are saved to Fmin_results.mat and the LaTeX
%   rows of the supplementary table to Fmin_rows.tex.
%
%   Usage: in MATLAB, cd to PlatEMO's root folder (the one containing
%   platemo.m) and call run_Fmin_study; the result files are written there.

    opt = struct('runs',10,'parallel',false,'Fmin',[0.5 0.75 1.0]);
    for i = 1 : 2 : numel(varargin), opt.(varargin{i}) = varargin{i+1}; end
    if isempty(which('RACE')) || isempty(which('MW2')), addpath(genpath(pwd)); end
    probs = {@MW2,@MW5,@MW11,@MW13,@LIRCMOP2,@LIRCMOP7,@DASCMOP2,@DASCMOP7,@C3_DTLZ4,@DC2_DTLZ3};
    names = cellfun(@func2str,probs,'UniformOutput',false);
    def   = {0.3,0.5,0.3,0.5,0.5,0.5,0.5,0.5,0.3,0.7,0.7,1.0,1.0};   % tau ... Fmin, Fmax
    nP = numel(probs); nF = numel(opt.Fmin); R = opt.runs;
    IGD = nan(nP,nF,R); HV = nan(nP,nF,R); RT = nan(nP,nF,R);
    jobs = [];
    for p = 1 : nP, for f = 1 : nF, for r = 1 : R, jobs(end+1,:) = [p f r]; end, end, end %#ok<AGROW>
    out = nan(size(jobs,1),3);
    if opt.parallel
        parfor j = 1 : size(jobs,1)
            out(j,:) = OneRun(probs{jobs(j,1)},def,opt.Fmin(jobs(j,2)),jobs(j,3));
        end
    else
        for j = 1 : size(jobs,1)
            out(j,:) = OneRun(probs{jobs(j,1)},def,opt.Fmin(jobs(j,2)),jobs(j,3));
            fprintf('%-10s Fmin=%.2f run %2d: IGD+ = %.4e\n',names{jobs(j,1)},opt.Fmin(jobs(j,2)),jobs(j,3),out(j,1));
        end
    end
    for j = 1 : size(jobs,1)
        IGD(jobs(j,1),jobs(j,2),jobs(j,3)) = out(j,1);
        HV(jobs(j,1),jobs(j,2),jobs(j,3))  = out(j,2);
        RT(jobs(j,1),jobs(j,2),jobs(j,3))  = out(j,3);
    end
    save('Fmin_results.mat','IGD','HV','RT','names','opt');
    T = Summarize(IGD,names,opt.Fmin);
end

function v = OneRun(probFun,def,Fmin,r)
    rng(r,'twister');
    par = def; par{12} = Fmin;
    Pro = probFun('N',100,'maxFE',100000);
    Alg = RACE('parameter',par,'save',1,'outputFcn',@(~,~)[]);
    Alg.Solve(Pro);
    P   = Alg.result{end,2};
    v   = [Pro.CalMetric('IGDp',P), Pro.CalMetric('HV',P), Alg.metric.runtime];
end

function T = Summarize(IGD,names,Fs)
% Mean IGD+ over valid runs, invalid runs, Wilcoxon against F_min = 1, average ranks
    nP = numel(names); nF = numel(Fs); d = find(Fs==1,1);
    M = nan(nP,nF); K = zeros(nP,nF); S = repmat('=',nP,nF); Rk = zeros(nP,nF);
    for p = 1 : nP
        key = zeros(1,nF);
        for f = 1 : nF
            x = squeeze(IGD(p,f,:)); v = x(~isnan(x));
            K(p,f) = sum(isnan(x));
            if ~isempty(v), M(p,f) = mean(v); end
            key(f) = M(p,f); if isnan(key(f)), key(f) = inf; end
            if f ~= d
                y = squeeze(IGD(p,d,:)); y = y(~isnan(y));
                if isempty(v) && ~isempty(y), S(p,f) = '-';
                elseif ~isempty(v) && isempty(y), S(p,f) = '+';
                elseif ~isempty(v) && ranksum(v,y) < 0.05
                    if mean(v) < mean(y), S(p,f) = '+'; else, S(p,f) = '-'; end
                end
            else
                S(p,f) = ' ';
            end
        end
        Rk(p,:) = tiedrank(key);
    end
    fprintf('\n%-10s',''); fprintf('   Fmin=%-11.2f',Fs); fprintf('\n');
    fid = fopen('Fmin_rows.tex','w');
    for p = 1 : nP
        fprintf('%-10s',names{p}); fprintf(fid,'%s',strrep(names{p},'_','-'));
        for f = 1 : nF
            fprintf('  %.3e%c[%d]',M(p,f),S(p,f),K(p,f));
            c = sprintf('$%.2e$',M(p,f)); if isnan(M(p,f)), c = 'NaN'; end
            if f ~= d, c = [c,'$^{',S(p,f),'}$']; end
            if K(p,f) > 0, c = sprintf('%s\\,[%d]',c,K(p,f)); end
            fprintf(fid,' & %s',c);
        end
        fprintf('\n'); fprintf(fid,' \\\\\n');
    end
    fprintf('%-10s','Avg. rank'); fprintf('  %-17.2f',mean(Rk,1)); fprintf('\n');
    fprintf(fid,'\\midrule\nAvg. rank'); fprintf(fid,' & %.2f',mean(Rk,1)); fprintf(fid,' \\\\\n');
    fprintf(fid,'$+/-/=$'); 
    for f = 1 : nF
        if f == d, fprintf(fid,' & --'); else, fprintf(fid,' & %d/%d/%d',sum(S(:,f)=='+'),sum(S(:,f)=='-'),sum(S(:,f)=='=')); end
    end
    fprintf(fid,' \\\\\n'); fclose(fid);
    T = struct('mean',M,'invalid',K,'sign',S,'rank',mean(Rk,1));
end
