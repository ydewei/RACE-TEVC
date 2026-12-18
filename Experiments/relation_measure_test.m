function R = relation_measure_test(varargin)
%RELATION_MEASURE_TEST  Controlled comparison of Spearman, Pearson and mutual information
%
%   R = relation_measure_test
%
%   Answers the question why RACE uses the Spearman rank correlation in
%   Eqs. (III.26)-(III.27) (Reviewer 3, comment 1.7). For every trial, n = 2N
%   = 200 samples of D = 30 variables are drawn, k = 5 variables are chosen
%   at random as the truly related ones, and a function f of these variables
%   (plus a weak dependence on all variables) is evaluated. Each measure
%   ranks the D variables by its relation with f; the score is the fraction
%   of the k truly related variables among the k top-ranked ones (recall@k).
%
%   Function types (s = weighted sum of the related variables):
%     linear         f = s
%     monotone       f = exp(4 s)                      (monotone nonlinear)
%     zero-inflated  f = max(0, s - Q_0.7(s))          (70% zeros, like a constraint violation)
%     heavy-tailed   f = s + 0.05 Cauchy noise         (outliers)
%     non-monotone   f = sum_i w_i (2 x_i - 1)^2        (U-shaped)
%   Sampling: 'uniform' (x ~ U[0,1]^D) or 'population' (x ~ N(0.5,0.1^2),
%   clipped), the latter imitating a converging population.
%   The runtime of one evaluation of D x 5 relations is also reported.
%   Results are printed and written to Results/relation_measure_test.tex
%   (rows of Table S-XIII of the supplementary material).
%
%   Name-value options: 'trials' (100), 'n' (200), 'D' (30), 'k' (5), 'bins' (8),
%   'results' (Experiments/Results)

    here = fileparts(mfilename('fullpath'));
    opt  = struct('trials',100,'n',200,'D',30,'k',5,'bins',8,'results',fullfile(here,'Results'));
    for i = 1 : 2 : numel(varargin)
        opt.(varargin{i}) = varargin{i+1};
    end
    rng(1,'twister');
    types    = {'linear','monotone','zero-inflated','heavy-tailed','non-monotone'};
    sampling = {'uniform','population'};
    measures = {'Spearman','Pearson','MI'};
    R = zeros(numel(sampling),numel(types),numel(measures));
    for s = 1 : numel(sampling)
        for t = 1 : numel(types)
            acc = zeros(opt.trials,numel(measures));
            for r = 1 : opt.trials
                if s == 1
                    X = rand(opt.n,opt.D);
                else
                    X = min(1,max(0,0.5+0.1*randn(opt.n,opt.D)));
                end
                S = randperm(opt.D,opt.k);
                w = 0.5 + 0.5*rand(1,opt.k);  w = w/sum(w);
                f = Generate(types{t},X,S,w);
                for m = 1 : numel(measures)
                    c = Measure(measures{m},X,f,opt.bins);
                    [~,order] = sort(c,'descend');
                    acc(r,m)  = numel(intersect(order(1:opt.k),S))/opt.k;
                end
            end
            R(s,t,:) = mean(acc,1);
        end
    end
    % Runtime of one relation update (D variables x 5 functions)
    X  = rand(opt.n,opt.D);  Y = rand(opt.n,5);
    rt = zeros(1,numel(measures));
    for m = 1 : numel(measures)
        tic;
        for i = 1 : 20
            Measure(measures{m},X,Y,opt.bins);
        end
        rt(m) = toc/20*1000;
    end
    % Output
    fprintf('\nRecall@%d of the truly related variables (%d trials, n = %d, D = %d)\n',opt.k,opt.trials,opt.n,opt.D);
    fprintf('%-12s %-15s','Sampling','Function'); fprintf('%10s',measures{:}); fprintf('\n');
    lines = {};
    for s = 1 : numel(sampling)
        for t = 1 : numel(types)
            fprintf('%-12s %-15s',sampling{s},types{t}); fprintf('%10.3f',squeeze(R(s,t,:))); fprintf('\n');
            lines{end+1} = sprintf('%s & %s & %s \\\\',sampling{s},types{t}, ...
                strjoin(arrayfun(@(x)sprintf('%.3f',x),squeeze(R(s,t,:))','UniformOutput',false),' & ')); %#ok<AGROW>
        end
    end
    fprintf('%-28s','Time per update (ms)'); fprintf('%10.2f',rt); fprintf('\n');
    lines{end+1} = sprintf('\\multicolumn{2}{l}{Time per update (ms)} & %s \\\\', ...
        strjoin(arrayfun(@(x)sprintf('%.2f',x),rt,'UniformOutput',false),' & '));
    [~,~] = mkdir(opt.results);
    fid = fopen(fullfile(opt.results,'relation_measure_test.tex'),'w');
    fprintf(fid,'%s\n',lines{:});
    fclose(fid);
end

function f = Generate(type,X,S,w)
    s  = X(:,S)*w(:);
    bg = 0.05*sum(X,2);
    switch type
        case 'linear'
            f = s + bg;
        case 'monotone'
            f = exp(4*s) + bg;
        case 'zero-inflated'
            g = s + bg;
            f = max(0,g-Quantile(g,0.7));
        case 'heavy-tailed'
            f = s + bg + 0.05*tan(pi*(rand(size(s))-0.5));   % Cauchy noise
        case 'non-monotone'
            f = ((2*X(:,S)-1).^2)*w(:) + bg;
    end
end

function C = Measure(name,X,Y,K)
    switch name
        case 'Spearman'
            C = min(1,abs(Standardize(TiedRank(X))'*Standardize(TiedRank(Y))));
        case 'Pearson'
            C = min(1,abs(Standardize(X)'*Standardize(Y)));
        case 'MI'
            n  = size(X,1);
            BX = min(K,max(1,ceil(TiedRank(X)*K/n)));
            BY = min(K,max(1,ceil(TiedRank(Y)*K/n)));
            C  = zeros(size(X,2),size(Y,2));
            for j = 1 : size(Y,2)
                by = BY(:,j);
                if all(by==by(1)), continue; end
                py = accumarray(by,1,[K 1])/n;
                for i = 1 : size(X,2)
                    bx = BX(:,i);
                    if all(bx==bx(1)), continue; end
                    pxy = accumarray([bx,by],1,[K K])/n;
                    px  = sum(pxy,2);
                    PP  = px*py';
                    nz  = pxy > 0;
                    C(i,j) = sum(pxy(nz).*log(pxy(nz)./PP(nz)))/log(K);
                end
            end
            C = min(1,max(0,C));
    end
end

function R = TiedRank(X)
    [n,m] = size(X);
    R = zeros(n,m);
    for j = 1 : m
        [s,order] = sort(X(:,j));
        group = cumsum([true;diff(s)~=0]);
        avg   = accumarray(group,(1:n)')./accumarray(group,1);
        R(order,j) = avg(group);
    end
end

function Z = Standardize(R)
    Z   = R - mean(R,1);
    nrm = sqrt(sum(Z.^2,1));
    Z(:,nrm<1e-12) = 0;
    nrm(nrm<1e-12) = 1;
    Z   = Z./nrm;
end

function q = Quantile(x,p)
    x = sort(x(:)); n = numel(x);
    pos = 1 + (n-1)*p; lo = floor(pos); hi = ceil(pos);
    q = x(lo) + (pos-lo)*(x(hi)-x(lo));
end
