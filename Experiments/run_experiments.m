function run_experiments(expName,varargin)
%RUN_EXPERIMENTS  Batch experiments for the revision of RACE (TEVC-00746-2026)
%
%   Put this folder inside the PlatEMO root (PlatEMO/Experiments) and call
%
%   run_experiments('main')          RACE on the 55 benchmark problems
%   run_experiments('main','withCompetitors',true)
%                                    also rerun the five compared algorithms
%   run_experiments('ablation')      RACE_woSAS, RACE_woMCR, RACE_woRGVS on the 55 problems
%   run_experiments('rwmop')         RACE and the five compared algorithms on the 48 RWMOPs
%                                    with M <= 3 ('rwset','paper15' for the old 15 problems)
%   run_experiments('rwtune','runs',10)
%                                    parameter study of RACE on the RWMOPs (13 settings of
%                                    TuneConfigs(), stored in Results/rwtune_<label>);
%                                    evaluate with hv_common.m and tune_summary.m
%   run_experiments('sensitivity')   one-at-a-time study of the 4 key parameters
%                                    (tau, lambda, xi, theta) x 3 levels on 10 problems
%   run_experiments('ablation2')     OPTIONAL extended ablation (not used in the paper):
%                                    behavior level  (RACE_woBf, RACE_woBc, RACE_woBd),
%                                    relation level  (RACE_Pearson, RACE_MI, RACE_RandSub),
%                                    mechanism level (RACE_noRev, RACE_noGuide, RACE_fixCR)
%   run_experiments('curves')        RACE and the five compared algorithms on the
%                                    problems analyzed in Section IV-E, saving 20
%                                    intermediate populations per run (convergence
%                                    curves, see plot_curves.m); stored in Results/curves
%   run_experiments('operator')      RACE_GA (GA-type operator) on the 55 problems,
%                                    stored next to RACE in Results/default, used in
%                                    the analysis of the operator effect (Section IV-E)
%
%   Name-value options
%   'runs'      number of independent runs            (default 20)
%   'N'         population size                       (default 100)
%   'maxFE'     maximum number of evaluations         (default 1e5)
%   'parallel'  use parfor if the toolbox is present  (default true)
%   'results'   output root folder                    (default Experiments/Results)
%   'problems'  cell array of problem handles that overrides the default set;
%               an entry may also be {handle,'M',2,...}, e.g. {{@LVO1,'M',2}}
%   'algorithms' cell array of algorithm handles that overrides the default set
%   'param'     {position,value,...} overriding RACE.ParameterSet for RACE jobs
%   'paramTag'  suffix of the result label for such runs (required with 'param')
%   'save'      number of saved populations per run (default 1; 'curves' uses 20)
%   'operator'  variation operator of RACE and its variants: 1 = DE-type
%               (default), 2 = GA-type (SBX). Runs with operator 2 are
%               stored under the label '<label>_GA', e.g. Results/default_GA;
%               the compared algorithms are not affected and stay in 'default'
%
%   Every run is saved as
%   <results>/<label>/Data/<Alg>/<Alg>_<Pro>_M<M>_D<D>_<run>.mat
%   (same layout as PlatEMO) containing 'result' (final population) and
%   'metric' (IGDp, HV, Feasible_rate, runtime and, for RACE, trace).
%   Existing files are skipped, so an interrupted batch can simply be
%   restarted. Run r always uses rng(r,'twister').

    here = fileparts(mfilename('fullpath'));
    opt  = struct('runs',20,'N',100,'maxFE',1e5,'parallel',true, ...
                  'platemo',fileparts(here),'results',fullfile(here,'Results'), ...
                  'problems',{{}},'algorithms',{{}},'withCompetitors',false,'operator',1,'save',[],'rwset','all','param',{{}},'paramTag','');
    for i = 1 : 2 : numel(varargin)
        opt.(varargin{i}) = varargin{i+1};
    end
    addpath(genpath(opt.platemo));

    switch lower(expName)
        case 'main'
            algs = {@RACE};
            if opt.withCompetitors
                algs = [algs,Competitors()];
            end
            jobs = MakeJobs('default',Pick(opt.algorithms,algs),{{}},Pick(opt.problems,Benchmarks()),opt.runs);
        case 'ablation'
            algs = {@RACE_woSAS,@RACE_woMCR,@RACE_woRGVS};
            jobs = MakeJobs('default',Pick(opt.algorithms,algs),{{}},Pick(opt.problems,Benchmarks()),opt.runs);
        case 'rwmop'
            algs = [{@RACE},Competitors()];
            jobs = MakeJobs('default',Pick(opt.algorithms,algs),{{}},Pick(opt.problems,RWMOPs(opt.rwset)),opt.runs);
        case 'rwtune'
            % Parameter study of RACE on the RWMOPs: every setting of
            % TuneConfigs() is stored under Results/rwtune_<label>; the
            % default setting is taken from the 'rwmop' experiment.
            [labels,params] = TuneConfigs();
            jobs = [];
            for k = 2 : numel(labels)
                jobs = [jobs,MakeJobs(['rwtune_',labels{k}],{@RACE},params(k), ...
                        Pick(opt.problems,RWMOPs(opt.rwset)),opt.runs)]; %#ok<AGROW>
            end
        case 'ablation2'
            algs = {@RACE_woBf,@RACE_woBc,@RACE_woBd,@RACE_Pearson,@RACE_MI,@RACE_RandSub, ...
                    @RACE_noRev,@RACE_noGuide,@RACE_fixCR};
            jobs = MakeJobs('default',Pick(opt.algorithms,algs),{{}},Pick(opt.problems,Benchmarks()),opt.runs);
        case 'operator'
            jobs = MakeJobs('default',Pick(opt.algorithms,{@RACE_GA}),{{}},Pick(opt.problems,Benchmarks()),opt.runs);
        case 'curves'
            algs = [{@RACE},Competitors()];
            jobs = MakeJobs('curves',Pick(opt.algorithms,algs),{{}},Pick(opt.problems,CurveProblems()),opt.runs);
            if isempty(opt.save)
                opt.save = 20;
            end
        case 'sensitivity'
            jobs = [];
            [names,defaults,grid,pos] = SensitivityGrid();
            probs = Pick(opt.problems,SensitivitySubset());
            for p = 1 : numel(names)
                for v = grid{p}
                    if abs(v-defaults(p)) < 1e-12
                        label = 'default';
                        param = {};
                    else
                        label = sprintf('sens_%s_%g',names{p},v);
                        param = cell(1,19);
                        param(pos{p}) = {v};      % theta sets thetaO and thetaC together
                    end
                    jobs = [jobs,MakeJobs(label,{@RACE},{param},probs,opt.runs)]; %#ok<AGROW>
                end
            end
            jobs = UniqueJobs(jobs);
        otherwise
            error('Unknown experiment "%s".',expName);
    end

    jobs = ApplyOperator(jobs,opt.operator);
    jobs = ApplyParam(jobs,opt.param,opt.paramTag);
    fprintf('%s: %d runs in total, results in %s\n',expName,numel(jobs),opt.results);
    usePar = opt.parallel && ~isempty(ver('parallel'));
    if usePar
        parfor i = 1 : numel(jobs)
            RunJob(jobs(i),opt);
        end
    else
        for i = 1 : numel(jobs)
            RunJob(jobs(i),opt);
        end
    end
    fprintf('%s finished.\n',expName);
end

%% ======================= Problem and algorithm sets =======================
function algs = Competitors()
    algs = {@CMOEA2S,@DVCEA,@PRCEA,@CMOEAAOP,@APSEA};
end

function probs = Benchmarks()
% The 55 problems of Section IV: 14 MW, 14 LIR-CMOP, 9 DAS-CMOP,
% 10 C-DTLZ/DC-DTLZ (default M and D of PlatEMO) and 8 LVO (M = 2)
    names = [arrayfun(@(i)sprintf('MW%d',i),1:14,'UniformOutput',false), ...
             arrayfun(@(i)sprintf('LIRCMOP%d',i),1:14,'UniformOutput',false), ...
             arrayfun(@(i)sprintf('DASCMOP%d',i),1:9,'UniformOutput',false), ...
             {'C1_DTLZ1','C1_DTLZ3','C2_DTLZ2','C3_DTLZ4','DC1_DTLZ1', ...
              'DC1_DTLZ3','DC2_DTLZ1','DC2_DTLZ3','DC3_DTLZ1','DC3_DTLZ3'}, ...
             arrayfun(@(i)sprintf('LVO%d',i),1:8,'UniformOutput',false)];
    probs = ToHandles(names);
    % A problem may be given as {handle,'Name',value,...}; LVO is used with M = 2
    for i = 1 : numel(probs)
        if strncmp(func2str(probs{i}),'LVO',3)
            probs{i} = {probs{i},'M',2};
        end
    end
end

function probs = RWMOPs(set)
% Real-world CMOPs of Kumar et al. (2021) in PlatEMO.
%   'all'    (default) all 48 problems with M <= 3, i.e., RWMOP1-50 without
%            RWMOP11 (M = 5) and RWMOP46 (M = 4); the rule needs no selection
%   'paper15' the 15 problems of the first revision draft (kept for reference)
    if nargin < 1 || isempty(set)
        set = 'all';
    end
    switch lower(set)
        case 'paper15'
            idx = [1 3 5 6 8 13 22 23 26 28 36 40 41 47 49];
        otherwise
            idx = setdiff(1:50,[11 46]);
    end
    names = arrayfun(@(i)sprintf('RWMOP%d',i),idx,'UniformOutput',false);
    probs = ToHandles(names);
end

function [labels,params] = TuneConfigs()
% Candidate parameter settings of RACE for the tuning study on the RWMOPs.
% Each entry overrides positions of RACE.ParameterSet:
%  1 tau 2 lambda 3 eta 4 alpha 5 beta 6 gamma 7 rC 8 xi 9 zeta 10 thetaO
%  11 thetaC 12 Fmin 13 Fmax 14 operator 15 adaptive 16 reverse 17 CR 18 adaptCR 19 Iobj
    C = { 'T00_default',     {};
          'T01_GA',          {14,2};
          'T02_Icv',         {19,0};
          'T03_Icv_GA',      {19,0,14,2};
          'T04_Fmin05',      {12,0.5};
          'T05_noRev',       {16,0};
          'T06_xi025',       {8,0.25};
          'T07_xi075',       {8,0.75};
          'T08_tau01',       {1,0.1};
          'T09_tau10',       {1,1.0};
          'T10_rC10',        {7,1.0};
          'T11_CR03',        {17,0.3};
          'T12_lambda1',     {2,1.0};
          'T13_theta05',     {10,0.5,11,0.5} };
    labels = C(:,1)';
    params = cell(1,size(C,1));
    for k = 1 : size(C,1)
        p  = cell(1,19);
        ov = C{k,2};
        for j = 1 : 2 : numel(ov)
            p{ov{j}} = ov{j+1};
        end
        params{k} = p;
    end
end

function probs = CurveProblems()
% Problems on which RACE was outperformed by APSEA or CMOEA-AOP in the original
% submission (Section IV-E; to be adjusted after the main experiment)
    probs = ToHandles({'MW1','MW4','MW11','MW12','MW14','LIRCMOP7','LIRCMOP9','LIRCMOP11', ...
                       'DASCMOP1','DASCMOP2','DASCMOP3','DASCMOP9'});
end

function probs = SensitivitySubset()
    probs = ToHandles({'MW2','MW5','MW11','MW13','LIRCMOP2','LIRCMOP7', ...
                       'DASCMOP2','DASCMOP7','C3_DTLZ4','DC2_DTLZ3'});
end

function [names,defaults,grid,pos] = SensitivityGrid()
% Four key parameters, three levels each (default in the middle or at one end):
%   tau    softmax temperature of the behavior scheduling (SAS)      position 1
%   lambda weight of the historical utility (SAS)                     position 2
%   xi     quantile of the boundary threshold (MCR)                   position 8
%   theta  quantile of related variables, thetaO = thetaC (RGVS)      positions 10, 11
    names    = {'tau','lambda','xi','theta'};
    defaults = [0.3 0.5 0.5 0.7];
    grid     = {[0.1 0.3 1.0], [0 0.5 1.0], [0.25 0.5 0.75], [0.5 0.7 0.9]};
    pos      = {1, 2, 8, [10 11]};
end

function name = ProbName(prob)
    if iscell(prob)
        name = func2str(prob{1});
    else
        name = func2str(prob);
    end
end

function probs = ToHandles(names)
    keep = cellfun(@(s)~isempty(which(s)),names);
    if any(~keep)
        warning('Problems not found on the path and skipped: %s',strjoin(names(~keep),', '));
    end
    probs = cellfun(@str2func,names(keep),'UniformOutput',false);
end

function x = Pick(override,default)
    if isempty(override)
        x = default;
    else
        x = override;
    end
end

%% ======================= Job handling =======================
function jobs = MakeJobs(label,algs,params,probs,runs)
    jobs = struct('label',{},'alg',{},'param',{},'prob',{},'run',{});
    for a = 1 : numel(algs)
        for q = 1 : numel(params)
            for p = 1 : numel(probs)
                for r = 1 : runs
                    jobs(end+1) = struct('label',label,'alg',algs{a},'param',{params{q}}, ...
                                         'prob',probs(p),'run',r); %#ok<AGROW>
                end
            end
        end
    end
end

function jobs = ApplyOperator(jobs,operator)
% Set the 14th parameter (operator) of RACE and its variants
    if operator == 1
        return;
    end
    for i = 1 : numel(jobs)
        if strncmp(func2str(jobs(i).alg),'RACE',4)
            param = jobs(i).param;
            if numel(param) < 14
                param{14} = [];
            end
            param{14}      = operator;
            jobs(i).param  = param;
            jobs(i).label  = [jobs(i).label,'_GA'];
        end
    end
end

function jobs = ApplyParam(jobs,param,tag)
% Override parameters of RACE and its variants, e.g. the setting selected by
% tune_summary: run_experiments('main','param',{19,0,14,2},'paramTag','T03')
% ({position,value,...} in the order of RACE.ParameterSet). Results are
% stored under '<label>_<tag>' so that they never mix with the default runs.
    if isempty(param)
        return;
    end
    if isempty(tag)
        error('Please give a ''paramTag'' for runs with modified parameters.');
    end
    for i = 1 : numel(jobs)
        if strncmp(func2str(jobs(i).alg),'RACE',4)
            p = jobs(i).param;
            if numel(p) < 19, p{19} = []; end
            for j = 1 : 2 : numel(param)
                p{param{j}} = param{j+1};
            end
            jobs(i).param = p;
            jobs(i).label = [jobs(i).label,'_',tag];
        end
    end
end

function jobs = UniqueJobs(jobs)
    key = arrayfun(@(j)sprintf('%s|%s|%s|%d',j.label,func2str(j.alg),ProbName(j.prob),j.run),jobs,'UniformOutput',false);
    [~,u] = unique(key,'stable');
    jobs  = jobs(u);
end

function RunJob(job,opt)
    folder = fullfile(opt.results,job.label);
    if ~exist(folder,'dir')
        mkdir(folder);
    end
    oldDir  = cd(folder);
    restore = onCleanup(@()cd(oldDir));
    algName = func2str(job.alg);
    try
        if iscell(job.prob)
            Pro = job.prob{1}('N',opt.N,'maxFE',opt.maxFE,job.prob{2:end});
        else
            Pro = job.prob('N',opt.N,'maxFE',opt.maxFE);
        end
        file = fullfile('Data',algName,sprintf('%s_%s_M%d_D%d_%d.mat',algName,class(Pro),Pro.M,Pro.D,job.run));
        if exist(file,'file')
            return;
        end
        rng(job.run,'twister');
        nSave = 1;
        if ~isempty(opt.save)
            nSave = opt.save;
        end
        Alg = job.alg('parameter',job.param,'save',nSave,'run',job.run,'outputFcn',@SaveOutput);
        Alg.Solve(Pro);
    catch err
        where = '';
        if ~isempty(err.stack)
            where = sprintf('%s line %d',err.stack(1).name,err.stack(1).line);
        end
        fid = fopen(fullfile(opt.results,'errors.log'),'a');
        fprintf(fid,'[%s] %s %s %s run %d: %s (%s)\n',datestr(now),job.label,algName, ...
                ProbName(job.prob),job.run,err.message,where);
        fclose(fid);
        fprintf(2,'FAILED: %s on %s run %d: %s\n',algName,ProbName(job.prob),job.run,err.message);
    end
end

function SaveOutput(Algorithm,Problem)
% Silent replacement of PlatEMO's DefaultOutput: saves the final result only
    if Problem.FE >= Problem.maxFE
        metName = {'IGDp','HV','Feasible_rate'};
        for i = 1 : numel(metName)
            Algorithm.CalMetric(metName{i});
        end
        result = Algorithm.result; %#ok<NASGU>
        metric = Algorithm.metric; %#ok<NASGU>
        folder = fullfile('Data',class(Algorithm));
        [~,~]  = mkdir(folder);
        file   = fullfile(folder,sprintf('%s_%s_M%d_D%d_%d.mat',class(Algorithm),class(Problem), ...
                          Problem.M,Problem.D,Algorithm.run));
        save(file,'result','metric');
        fprintf('%s on %s run %d: %.1fs\n',class(Algorithm),class(Problem),Algorithm.run,Algorithm.metric.runtime);
    end
end
