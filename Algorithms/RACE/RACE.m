classdef RACE < ALGORITHM
% <2026> <multi/many> <real/integer> <constrained/none>
% Relation-aware cooperative evolutionary algorithm
% tau    --- 0.3 --- Softmax temperature of behavior scheduling, Eq. (III.10)
% lambda --- 0.5 --- Weight of historical utility, Eq. (III.10)
% eta    --- 0.3 --- Update rate of behavior utility, Eq. (III.9)
% alpha  --- 0.5 --- Weight of infeasibility in the feasibility demand, Eq. (III.8)
% beta   --- 0.5 --- Weight of feasibility in the convergence demand, Eq. (III.8)
% gamma  --- 0.5 --- Weight of activation frequency in constraint criticality, Eq. (III.13)
% rC     --- 0.5 --- Ratio of critical constraints, L_c = ceil(rC*L), Eq. (III.14)
% xi     --- 0.5 --- Quantile level of the adaptive boundary threshold, Eq. (III.16)
% zeta   --- 0.3 --- Update rate of the relation estimates, Eqs. (III.28)-(III.29)
% thetaO --- 0.7 --- Quantile level of objective-related variables, Eq. (III.31)
% thetaC --- 0.7 --- Quantile level of constraint-related variables, Eq. (III.31)
% Fmin   --- 1.0 --- Minimum perturbation factor, Eq. (III.37)
% Fmax   --- 1.0 --- Maximum perturbation factor (also the diversity scale)
% operator --- 1 --- Variation operator in Eq. (III.36) (1. DE-type differential perturbation 2. GA-type SBX)
% adaptive --- 1 --- Progress-adaptive search (1. on: elite guidance of b^c and stagnation-driven diversity 0. off)
% reverse --- 1 --- Reversed exploration of infeasible regions when infeasibility stagnates (1. on 0. off)
% CR     --- 0.5 --- Crossover rate in the subspace (DE only); initial mean when adaptCR = 1
% adaptCR --- 1 --- Success-history adaptation of CR (1. on 0. off: fixed CR)
% Iobj   --- 1 --- Selection in R^I (1. SPEA2 on objectives only 0. search potential of the original manuscript)

%--------------------------------------------------------------------------
% Implementation of RACE following Section III of the manuscript
% (TEVC-00746-2026, revised version). Each block is annotated with the
% corresponding equation / algorithm line. All fixed constants are
% collected in RACE.Constants. The three core components can be switched
% off by overriding Components() (see RACE_woSAS, RACE_woMCR, RACE_woRGVS).
%
% Behaviors : b = 1 (feasibility, b^f), 2 (convergence, b^c), 3 (diversity, b^d)
% Regions   : r = 1 (strictly feasible R^F), 2 (near-feasible boundary R^B),
%             3 (promising infeasible R^I)
%--------------------------------------------------------------------------

    methods
        function main(Algorithm,Problem)
            %% Parameter setting
            [tau,lambda,eta,alpha,beta,gamma,rC,xi,zeta,thetaO,thetaC,Fmin,Fmax,operator,adaptive,reverse,CR,adaptCR,Iobj] = ...
                Algorithm.ParameterSet(0.3,0.5,0.3,0.5,0.5,0.5,0.5,0.5,0.3,0.7,0.7,1.0,1.0,1,1,1,0.5,1,1);
            Comp  = Algorithm.Components();
            % Mechanism-level ablation variants switch off single mechanisms
            if isfield(Comp,'adaptive'), adaptive = Comp.adaptive; end
            if isfield(Comp,'reverse'),  reverse  = Comp.reverse;  end
            if isfield(Comp,'adaptCR'),  adaptCR  = Comp.adaptCR;  end
            if isfield(Comp,'operator'), operator = Comp.operator; end
            Const = RACE.Constants(Problem);
            N     = Problem.N;
            No    = Problem.N;          % offspring budget per generation

            %% Initialization (Algorithm 1, lines 1-2)
            Population = Problem.Initialization();
            Archive    = RACE.UpdateArchive(Population,N);
            U          = zeros(1,3);    % behavior utilities U^b
            Hist       = struct('z',[],'stall',0,'Dmax',0,'cvBest',inf,'cvStall',0,'muCR',CR);
            Rel        = RACE.InitRelation(Problem.D);
            Rel        = RACE.PushRepository(Rel,Population,Const.Hmax);
            Algorithm.metric.trace = zeros(0,21);   % see README for the column layout
            Algorithm.metric.kappa = zeros(0,size(Population.cons,2)+1);  % [FE, kappa_1..kappa_L]
            % Accumulated wall-clock time (s) of the components of one generation:
            % [scheduling, partition of P_t, relations+subspaces, reproduction,
            %  function evaluation, cooperative selection+archive+feedback]
            Algorithm.metric.timing = zeros(1,6);
            t          = 0;

            %% Optimization (Algorithm 1, lines 3-17)
            while Algorithm.NotTerminated(RACE.Output(Archive,Population))
                t = t + 1;

                %% B. State-aware multi-behavior scheduling, Eqs. (III.1)-(III.11)
                tm = tic;
                [s,Hist] = RACE.EvolutionaryState(Population,Archive,Hist,Const,adaptive);
                if Comp.SAS
                    Phi = [alpha*(1-s.rho)+(1-alpha)*s.V, ...       % phi^f
                           beta*s.rho+(1-beta)*s.sigma, ...         % phi^c
                           1-s.Dhat];                               % phi^d
                    if adaptive
                        % Stagnation also raises the diversity demand
                        Phi(3) = (1-s.sigma)*(1-s.Dhat) + s.sigma;
                    end
                    Qb  = Phi + lambda*U;                           % Eq. (III.10)
                    Pi  = exp((Qb-max(Qb))/tau);                    % Eq. (III.10)
                    Pi  = Pi/sum(Pi);
                else
                    Pi  = ones(1,3)/3;
                end
                % Behavior-level ablation: removed behaviors receive no offspring
                Pi = Pi.*Comp.Behaviors;
                Pi = Pi/sum(Pi);
                Nb = RACE.AllocateBehavior(No,Pi,Const.Nmin,Comp.Behaviors);

                %% Reversed exploration: no feasible solution has been found and the
                % minimum constraint violation has not decreased for Gs generations,
                % i.e., the violation gives no usable search direction
                revMode = reverse && isempty(Archive) && Hist.cvStall >= Const.Gs;

                Algorithm.metric.timing(1) = Algorithm.metric.timing(1) + toc(tm);

                %% C. Critical constraints and regions of P_t, Eqs. (III.12)-(III.25)
                tm   = tic;
                Info = RACE.ConstraintInfo(Population.cons,gamma,rC,xi,Const);
                if Comp.MCR
                    Label = RACE.RegionLabel(Info);
                    nReg  = accumarray(Label,1,[3 1])';
                    Nbr   = RACE.AllocateBehaviorRegion(Nb,Const.Omega,nReg);
                else
                    Label = ones(length(Population),1);
                    nReg  = [length(Population),0,0];
                    Nbr   = [Nb(:),zeros(3,2)];
                end

                Algorithm.metric.timing(2) = Algorithm.metric.timing(2) + toc(tm);

                %% D. Relation-guided variable subspaces, Eqs. (III.26)-(III.34)
                tm = tic;
                if Comp.RGVS
                    Rel = RACE.UpdateRelation(Rel,zeta,Comp.Corr);
                    Sub = RACE.Subspaces(Rel,Info,thetaO,thetaC,Fmin,Fmax,Const);
                else
                    Sub = RACE.FullSpace(Problem.D,Fmin,Fmax);
                end

                Algorithm.metric.timing(3) = Algorithm.metric.timing(3) + toc(tm);

                %% Offspring generation, Eqs. (III.35)-(III.36) and Algorithm 3
                tm = tic;
                % Elite guidance of the convergence behavior, weakened by stagnation
                if adaptive && ~isempty(Archive)
                    ArcDec = Archive.decs;
                    gw     = 1 - s.sigma;
                else
                    ArcDec = [];
                    gw     = 0;
                end
                if adaptCR
                    CRuse = -max(Hist.muCR,1e-3);   % negative value: sample CR ~ N(muCR,0.1) per offspring
                else
                    CRuse = CR;
                end
                % R^I keeps its normal (objective-minimizing) direction even during
                % reversed exploration, so that both directions are searched at once
                useIobj = Iobj;
                [OffDec,Tag,Rate,CRv] = RACE.Reproduction(Problem,Population,Info,Label,Nbr,Sub,Comp.MCR,operator,ArcDec,gw,revMode,CRuse,useIobj,Const);
                Algorithm.metric.timing(4) = Algorithm.metric.timing(4) + toc(tm);
                tm = tic;
                Offspring = Problem.Evaluation(OffDec);
                Algorithm.metric.timing(5) = Algorithm.metric.timing(5) + toc(tm);
                tm = tic;
                % Stagnation of the minimum constraint violation (relative decrease < 1e-3)
                cvMin = min(sum(max(0,Offspring.cons),2));
                if cvMin < Hist.cvBest*(1-1e-3)
                    Hist.cvBest  = cvMin;
                    Hist.cvStall = 0;
                else
                    Hist.cvStall = Hist.cvStall + 1;
                end
                if adaptive
                    % Front progress: some feasible offspring dominates an archived solution
                    if RACE.FrontProgress(Archive,Offspring)
                        Hist.stall = 0;
                    else
                        Hist.stall = Hist.stall + 1;
                    end
                end
                Rel.freq  = (1-zeta)*Rel.freq + zeta*Rate;

                %% Multi-layer constraint-region cooperative selection (Algorithm 2)
                Q    = [Population,Offspring];
                TagQ = [zeros(1,length(Population)),Tag];
                if Comp.MCR
                    InfoQ = RACE.ConstraintInfo(Q.cons,gamma,rC,xi,Const);
                    Quota = RACE.LargestRemainder(N,Pi*Const.Omega);
                    Next  = RACE.RegionSelection(Q.objs,InfoQ,Quota,N,revMode,useIobj,Const);
                else
                    Next  = RACE.CDPSelection(Q.objs,Q.cons,N);
                end
                nP = length(Population);
                Population = Q(Next);
                % Success-history adaptation of CR (JADE): mean CR of surviving offspring
                if adaptCR && operator ~= 2
                    Surv = Next(Next>nP) - nP;
                    Surv = Surv(~isnan(CRv(Surv)));
                    if ~isempty(Surv)
                        Hist.muCR = (1-Const.cCR)*Hist.muCR + Const.cCR*mean(CRv(Surv));
                    end
                end

                %% Feedback updating, Eq. (III.9)
                for b = 1 : 3
                    S    = sum(TagQ(Next)==b)/(sum(Tag==b)+Const.small);
                    U(b) = (1-eta)*U(b) + eta*S;
                end
                Archive = RACE.UpdateArchive([Archive,Offspring],N);
                Rel     = RACE.PushRepository(Rel,Offspring,Const.Hmax);
                Algorithm.metric.timing(6) = Algorithm.metric.timing(6) + toc(tm);

                %% Trace for analysis (every Const.traceGap generations)
                if mod(t,Const.traceGap) == 0
                    Algorithm.metric.trace(end+1,:) = [Problem.FE,Pi,nReg,Sub.sizes, ...
                        s.rho,s.sigma,s.Dhat,numel(Info.Cstar),Info.eps,revMode,Hist.muCR];
                    Algorithm.metric.kappa(end+1,:) = [Problem.FE,Info.kappa(:)'];
                end
            end
        end
    end

    methods(Access = protected)
        function Comp = Components(~)
        % Switches of the three core components (overridden by ablation variants)
        %   SAS, MCR, RGVS : component switches
        %   Behaviors      : [b^f b^c b^d], false removes a behavior
        %   Corr           : relation measure 'spearman' | 'pearson' | 'mi' | 'random'
        %   adaptive, reverse, adaptCR, operator (optional fields) override the
        %   corresponding parameters (mechanism-level ablation)
            Comp = struct('SAS',true,'MCR',true,'RGVS',true, ...
                          'Behaviors',true(1,3),'Corr','spearman');
        end
    end

    methods(Static, Access = protected)
        %% ================= Constants =================
        function C = Constants(Problem)
            C.Omega    = [0.2 0.4 0.4;        % b^f : mainly R^B and R^I
                          0.6 0.4 0.0;        % b^c : mainly R^F and R^B
                          1/3 1/3 1/3];       % b^d : all three regions
            C.omegaP   = [1 1 1]/3;           % omega_1..3 in the search potential of the original manuscript
            C.Nmin     = ceil(0.05*Problem.N);% minimum offspring per behavior
            C.Hmax     = 2*Problem.N;         % capacity of relation repository H_t
            C.deltaS   = 1e-3;                % stagnation threshold of Delta^c_t
            C.Gs       = 10;                  % generations to reach sigma_t = 1
            C.pm       = 1/Problem.D;         % low mutation probability
            C.disM     = 20;                  % distribution index of polynomial mutation
            C.disC     = [20 20 5];           % SBX distribution index of b^f, b^c, b^d (operator = 2)
            C.qLow     = 0.25;                % quantile of "less frequently perturbed" variables
            C.small    = 1e-12;               % epsilon in the equations
            C.cCR      = 0.1;                 % learning rate of muCR (JADE)
            C.sdCR     = 0.1;                 % standard deviation of the sampled CR
            C.traceGap = 5;
        end

        %% ================= B. State characterization =================
        function [s,Hist] = EvolutionaryState(Population,Archive,Hist,Const,adaptive)
            PopObj = Population.objs;
            Info   = RACE.Violation(Population.cons,Const);
            s.rho  = mean(Info.CV==0);                              % Eq. (III.2)
            if isempty(Info.vt)
                s.V = 0;
            else
                s.V = mean(Info.vt(:));                             % Eq. (III.3)
            end
            % Ideal point of the feasible archive (of P_t if the archive is empty)
            if isempty(Archive)
                z = min(PopObj,[],1);
            else
                z = min(Archive.objs,[],1);
            end
            if isempty(Hist.z)
                dc = 1;
            else
                dc = norm(Hist.z-z)/(norm(Hist.z)+Const.small);    % original manuscript
            end
            Hist.z = z;
            % Convergence-stagnation degree: number of consecutive generations
            % without progress, normalized by Gs and capped at 1. Progress is
            % Delta^c_t >= deltaS (adaptive = 0), or some feasible offspring
            % dominating an archived solution (adaptive = 1, updated in main)
            if ~adaptive
                if dc < Const.deltaS
                    Hist.stall = Hist.stall + 1;
                else
                    Hist.stall = 0;
                end
            end
            s.dc    = dc;
            s.sigma = min(1,Hist.stall/Const.Gs);
            % Diversity, Eq. (III.4), normalized by its historical maximum
            ObjN = RACE.Normalize(PopObj);
            n    = size(ObjN,1);
            if n > 1
                Dis = pdist2(ObjN,ObjN);
                Dis(logical(eye(n))) = inf;
                Dt  = mean(min(Dis,[],2));
            else
                Dt  = 0;
            end
            Hist.Dmax = max(Hist.Dmax,Dt);
            s.D    = Dt;
            s.Dhat = Dt/(Hist.Dmax+Const.small);
        end

        function Nb = AllocateBehavior(No,Pi,Nmin,Active)
        % N^b = Nmin + largest-remainder rounding of (No-3*Nmin)*pi^b, Eq. (III.11)
        % Active (1x3 logical) marks the behaviors that are used; a removed
        % behavior (behavior-level ablation) receives neither Nmin nor budget
            if nargin < 4
                Active = true(1,3);
            end
            nA   = sum(Active);
            Nmin = min(Nmin,floor(No/nA));
            Nb   = Nmin*double(Active) + RACE.LargestRemainder(No-nA*Nmin,Pi.*Active);
        end

        %% ================= C. Constraint regions =================
        function Info = Violation(PopCon,Const)
        % nu_l(x) and its normalized form, Eq. (III.1)
            n       = size(PopCon,1);
            v       = max(0,PopCon);
            Info.CV = sum(v,2);
            Info.vt = v./repmat(max(v,[],1)+Const.small,n,1);
        end

        function Info = ConstraintInfo(PopCon,gamma,rC,xi,Const)
            Info  = RACE.Violation(PopCon,Const);
            L     = size(PopCon,2);
            A     = mean(Info.vt>0,1);                              % Eq. (III.12)
            B     = mean(Info.vt,1);                                % Eq. (III.12)
            kappa = gamma*A + (1-gamma)*B/(sum(B)+Const.small);     % Eq. (III.13)
            Lc    = min(L,max(1,ceil(rC*L)));
            [~,rank]   = sort(kappa,'descend');
            Cstar      = rank(1:Lc);                                % Eq. (III.14)
            Info.Cstar = Cstar(kappa(Cstar)>0);
            Info.kappa = kappa;
            Info.CVw   = Info.vt*kappa'/(sum(kappa)+Const.small);   % Eq. (III.15)
            Infeasible = Info.CV > 0;
            if any(Infeasible)
                Info.eps = RACE.Quantile(Info.CVw(Infeasible),xi);  % Eq. (III.16)
            else
                Info.eps = 0;
            end
        end

        function Label = RegionLabel(Info)
        % 1: R^F, Eq. (III.17); 2: R^B, Eq. (III.18); 3: candidates of R^I, Eq. (III.19)
            Label = 3*ones(length(Info.CV),1);
            Label(Info.CV>0 & Info.CVw<=Info.eps) = 2;
            Label(Info.CV==0) = 1;
        end

        function Nbr = AllocateBehaviorRegion(Nb,Omega,nReg)
        % Behavior-region budgets, Eq. (III.24). Since each row of Omega sums
        % to one, Eq. (III.24) equals splitting N^b by omega^{b,r}. The
        % preference for an empty region is redistributed proportionally to
        % the non-empty regions of the same behavior.
            Nbr   = zeros(3,3);
            Avail = nReg > 0;
            for b = 1 : 3
                w = Omega(b,:).*Avail;
                if sum(w) <= 0
                    w = double(Avail);
                end
                Nbr(b,:) = RACE.LargestRemainder(Nb(b),w);
            end
        end

        function P = SearchPotential(PopObj,CVw,Idx,Const,revMode)
        % Search potential of infeasible solutions, original manuscript (used only when Iobj = 0). Idx are the
        % solutions with CV^w > epsilon_t; nondomination rank, weighted
        % violation and sparsity are min-max normalized within Idx.
            m = numel(Idx);
            if m == 0
                P = zeros(0,1);
                return;
            elseif m == 1
                P = 1;
                return;
            end
            ObjN    = RACE.Normalize(PopObj);
            ObjN    = ObjN(Idx,:);
            if revMode
                % Reversed exploration: solutions with larger objective values
                % are regarded as more promising
                FrontNo = NDSort(-PopObj(Idx,:),inf);
            else
                FrontNo = NDSort(PopObj(Idx,:),inf);
            end
            rHat    = (FrontNo(:)-1)/max(1,max(FrontNo)-1);
            cvHat   = RACE.Normalize(CVw(Idx));
            Dis     = pdist2(ObjN,ObjN);
            Dis(logical(eye(m))) = inf;
            dHat    = RACE.Normalize(min(Dis,[],2));
            P = Const.omegaP(1)*(1-rHat) + Const.omegaP(2)*(1-cvHat) + Const.omegaP(3)*dHat;
        end

        function Next = RegionSelection(PopObj,Info,Quota,N,revMode,useIobj,Const)
        % Algorithm 2: regions are rebuilt on Q_t, each region r keeps up to
        % Quota(r) = sum_b N^{b,r}_t solutions, and the unused quota of a small
        % region is passed on in the order R^F -> R^B -> R^I.
            Label = RACE.RegionLabel(Info);
            nReg  = accumarray(Label,1,[3 1])';
            Take  = min(Quota,nReg);
            Rest  = N - sum(Take);
            for r = 1 : 3
                add     = min(Rest,nReg(r)-Take(r));
                Take(r) = Take(r) + add;
                Rest    = Rest - add;
            end
            % R^F: dominance and density (Algorithm 2, line 12), SPEA2 selection
            IdxF = find(Label==1);
            SelF = IdxF(RACE.SPEA2Select(RACE.Normalize(PopObj(IdxF,:)),[],Take(1)));
            % R^B: objectives, CV^w and boundary diversity (line 13), SPEA2
            % selection on the augmented vector [normalized objectives, CV^w]
            IdxB = find(Label==2);
            ObjB = PopObj(IdxB,:);
            if revMode
                ObjB = -ObjB;   % reversed exploration
            end
            SelB = IdxB(RACE.SPEA2Select([RACE.Normalize(ObjB),Info.CVw(IdxB)],[],Take(2)));
            % R^I: top-N_I solutions by objective-only SPEA2 (Iobj = 1) or search potential (Iobj = 0) (line 14)
            IdxI = find(Label==3);
            if useIobj
                % R^I as an unconstrained exploration region: SPEA2 selection on
                % the (normalized) objectives only, ignoring constraint violations
                SelI = IdxI(RACE.SPEA2Select(RACE.Normalize(PopObj(IdxI,:)),[],Take(3)));
            else
                P    = RACE.SearchPotential(PopObj,Info.CVw,IdxI,Const,revMode);
                [~,rank] = sort(P,'descend');
                SelI = IdxI(rank(1:Take(3)));
            end
            Next = [SelF(:);SelB(:);SelI(:)];
        end

        function Next = CDPSelection(PopObj,PopCon,N)
        % SPEA2 selection with constrained dominance (used by RACE_woMCR)
            Next = RACE.SPEA2Select(RACE.Normalize(PopObj),PopCon,N);
        end

        %% ---------- SPEA2 selection mechanism (Zitzler et al., 2001) ----------
        function Fitness = SPEA2Fitness(F,PopCon)
        % SPEA2 fitness = raw fitness (strength of dominators) + density.
        % With PopCon, dominance is the constrained dominance principle.
        % Smaller is better; nondominated solutions have Fitness < 1.
            n = size(F,1);
            if n <= 1
                Fitness = zeros(1,n);
                return;
            end
            if nargin < 2 || isempty(PopCon)
                CV = zeros(n,1);
            else
                CV = sum(max(0,PopCon),2);
            end
            Dominate = false(n);
            for i = 1 : n
                ParetoDom = all(F(i,:)<=F,2) & any(F(i,:)<F,2);
                Dominate(i,:) = (CV(i)<CV | (CV(i)==CV & ParetoDom))';
            end
            S = sum(Dominate,2);
            R = zeros(1,n);
            for i = 1 : n
                R(i) = sum(S(Dominate(:,i)));
            end
            Distance = pdist2(F,F);
            Distance(logical(eye(n))) = inf;
            Distance = sort(Distance,2);
            k = max(1,min(n-1,floor(sqrt(n))));
            D = 1./(Distance(:,k)+2);
            Fitness = R + D';
        end

        function Sel = SPEA2Select(F,PopCon,k)
        % SPEA2 environmental selection of k rows of F (column of indices):
        % keep all solutions with fitness < 1, fill by fitness if fewer than k,
        % or remove by the SPEA2 truncation operator if more than k
            n = size(F,1);
            if k >= n
                Sel = (1:n)';
                return;
            elseif k <= 0
                Sel = zeros(0,1);
                return;
            end
            Fitness = RACE.SPEA2Fitness(F,PopCon);
            Next    = Fitness < 1;
            if sum(Next) < k
                [~,Rank] = sort(Fitness);
                Next(Rank(1:k)) = true;
            elseif sum(Next) > k
                Temp = find(Next);
                Del  = RACE.SPEA2Truncation(F(Temp,:),numel(Temp)-k);
                Next(Temp(Del)) = false;
            end
            Sel = reshape(find(Next),[],1);
        end

        function Del = SPEA2Truncation(F,K)
        % Iteratively remove the solution whose sorted distances to the
        % others are lexicographically smallest (SPEA2 archive truncation)
            n        = size(F,1);
            Distance = pdist2(F,F);
            Distance(logical(eye(n))) = inf;
            Del = false(1,n);
            while sum(Del) < K
                Remain   = find(~Del);
                Temp     = sort(Distance(Remain,Remain),2);
                [~,Rank] = sortrows(Temp);
                Del(Remain(Rank(1))) = true;
            end
        end

        function Archive = UpdateArchive(Candidate,N)
        % Feasible nondominated archive A_t with capacity N (SPEA2 truncation)
            Archive = [];
            if isempty(Candidate)
                return;
            end
            Candidate = Candidate(all(Candidate.cons<=0,2));
            if isempty(Candidate)
                return;
            end
            [~,Unique] = unique(Candidate.objs,'rows','stable');
            Candidate  = Candidate(Unique);
            FrontNo    = NDSort(Candidate.objs,1);
            Candidate  = Candidate(FrontNo==1);
            if length(Candidate) > N
                Del       = RACE.SPEA2Truncation(RACE.Normalize(Candidate.objs),length(Candidate)-N);
                Candidate = Candidate(~Del);
            end
            Archive = Candidate;
        end

        function prog = FrontProgress(Archive,Offspring)
        % True if a feasible offspring dominates at least one archived solution
        % (or is the first feasible solution found)
            prog = false;
            Feas = Offspring(all(Offspring.cons<=0,2));
            if isempty(Feas)
                return;
            elseif isempty(Archive)
                prog = true;
                return;
            end
            FO = Feas.objs;
            FA = Archive.objs;
            for i = 1 : size(FO,1)
                if any(all(FO(i,:)<=FA,2) & any(FO(i,:)<FA,2))
                    prog = true;
                    return;
                end
            end
        end

        function P = Output(Archive,Population)
        % The feasible archive is reported (Algorithm 1, line 18); the
        % population is reported while no feasible solution has been found
            if isempty(Archive)
                P = Population;
            else
                P = Archive;
            end
        end

        %% ================= D. Relation-guided variable subspaces =================
        function Rel = InitRelation(D)
            Rel.HDec = [];
            Rel.HObj = [];
            Rel.HCon = [];
            Rel.Rvo  = [];
            Rel.Rvc  = [];
            Rel.freq = zeros(1,D);
        end

        function Rel = PushRepository(Rel,Solutions,Hmax)
        % H_t keeps the Hmax most recently evaluated solutions (FIFO)
            Rel.HDec = [Rel.HDec;Solutions.decs];
            Rel.HObj = [Rel.HObj;Solutions.objs];
            Rel.HCon = [Rel.HCon;max(0,Solutions.cons)];
            n = size(Rel.HDec,1);
            if n > Hmax
                Rel.HDec = Rel.HDec(n-Hmax+1:end,:);
                Rel.HObj = Rel.HObj(n-Hmax+1:end,:);
                Rel.HCon = Rel.HCon(n-Hmax+1:end,:);
            end
        end

        function Rel = UpdateRelation(Rel,zeta,corrType)
        % corrType: 'spearman' (RACE), 'pearson', 'mi' or 'random' (ablation of the
        % relation measure; 'random' keeps the subspace sizes but assigns
        % the variables to the subspaces at random)
            if nargin < 3
                corrType = 'spearman';
            end
            switch lower(corrType)
                case 'pearson'
                    Rvo = RACE.PearsonAbs(Rel.HDec,Rel.HObj);
                    Rvc = RACE.PearsonAbs(Rel.HDec,Rel.HCon);
                case 'mi'
                    Rvo = RACE.MutualInfo(Rel.HDec,Rel.HObj);
                    Rvc = RACE.MutualInfo(Rel.HDec,Rel.HCon);
                case 'random'
                    Rvo = rand(size(Rel.HDec,2),size(Rel.HObj,2));
                    Rvc = rand(size(Rel.HDec,2),size(Rel.HCon,2));
                otherwise
                    Rvo = RACE.SpearmanAbs(Rel.HDec,Rel.HObj);      % Eq. (III.26)
                    Rvc = RACE.SpearmanAbs(Rel.HDec,Rel.HCon);      % Eq. (III.27)
            end
            if isempty(Rel.Rvo)
                Rel.Rvo = Rvo;
                Rel.Rvc = Rvc;
            else
                Rel.Rvo = (1-zeta)*Rel.Rvo + zeta*Rvo;              % Eq. (III.28)
                Rel.Rvc = (1-zeta)*Rel.Rvc + zeta*Rvc;              % Eq. (III.29)
            end
        end

        function Sub = Subspaces(Rel,Info,thetaO,thetaC,Fmin,Fmax,Const)
            D  = size(Rel.Rvo,1);
            So = mean(Rel.Rvo,2)';                                  % Eq. (III.30)
            if isempty(Info.Cstar)
                Sc = zeros(1,D);
            else
                kBar = Info.kappa(Info.Cstar)/sum(Info.kappa(Info.Cstar));
                Sc   = (Rel.Rvc(:,Info.Cstar)*kBar(:))';            % Eq. (III.30)
            end
            Ho = So >= RACE.Quantile(So,thetaO) & So > 0;           % Eq. (III.31)
            Hc = Sc >= RACE.Quantile(Sc,thetaC) & Sc > 0;           % Eq. (III.31)
            Vb = Ho & Hc;                                           % Eq. (III.32)
            Vc = Hc & ~Vb;                                          % Eq. (III.32)
            Vo = Ho & ~Vb;
            Ve = ~(Vb | Vc | Vo);                                   % Eq. (III.32)
            Sf = Vc | Vb;                                           % Eq. (III.34)
            Sc_ = Vo | Vb;
            Sd = Ve | (Rel.freq <= RACE.Quantile(Rel.freq,Const.qLow));
            % Edge cases: an empty subspace falls back to a non-empty one
            if ~any(Sf),  Sf  = Sc_;        end
            if ~any(Sf),  Sf  = true(1,D);  end
            if ~any(Sc_), Sc_ = true(1,D);  end
            if ~any(Sd),  Sd  = true(1,D);  end
            Sub.S = [Sf;Sc_;Sd];
            Sub.F = [Fmin+(Fmax-Fmin)*Sc;                           % Eq. (III.37)
                     Fmin+(Fmax-Fmin)*So;                           % Eq. (III.37)
                     Fmax*ones(1,D)];                               % F^d
            Sub.sizes = [nnz(Vb),nnz(Vc),nnz(Vo),nnz(Ve),nnz(Sf),nnz(Sc_),nnz(Sd)];
        end

        function Sub = FullSpace(D,Fmin,Fmax)
        % Without RGVS: all behaviors perturb all variables with constant factors
            Sub.S = true(3,D);
            Sub.F = [repmat((Fmin+Fmax)/2,2,D);Fmax*ones(1,D)];
            Sub.sizes = [0,0,0,D,D,D,D];
        end

        %% ================= Offspring generation =================
        function [OffDec,Tag,Rate,CRv] = Reproduction(Problem,Population,Info,Label,Nbr,Sub,useRegion,operator,ArcDec,gw,revMode,CR,useIobj,Const)
            PopDec = Population.decs;
            PopObj = Population.objs;
            PopCon = Population.cons;
            [n,D]  = size(PopDec);
            Lower  = RACE.Bound(Problem.lower,D);
            Upper  = RACE.Bound(Problem.upper,D);
            nOff   = sum(Nbr(:));
            OffDec = zeros(nOff,D);
            Tag    = zeros(1,nOff);
            CRv    = nan(1,nOff);
            Count  = zeros(1,D);
            k      = 0;
            for r = 1 : 3
                if sum(Nbr(:,r)) == 0
                    continue;
                end
                [Pool,Fit1,Fit2] = RACE.ParentPool(PopObj,PopCon,Info,Label,r,useRegion,revMode,useIobj,Const);
                for b = 1 : 3
                    m = Nbr(b,r);
                    if m == 0
                        continue;
                    end
                    % x^1 by binary tournament within region r, x^2 and x^3 at
                    % random from region r (from P_t if |r| < 3)
                    i1 = Pool(TournamentSelection(2,m,Fit1,Fit2));
                    i1 = i1(:);
                    [i2,i3] = RACE.AuxiliaryParents(i1,Pool,n);
                    X1   = PopDec(i1,:);
                    Mask = repmat(Sub.S(b,:),m,1);
                    if operator ~= 2 && CR < 1
                        % Binomial crossover within S^b: each variable of the
                        % subspace is perturbed with probability CR (at least one).
                        % CR < 0 means adaptive CR: CR_i ~ N(-CR,sdCR) per offspring
                        if CR < 0
                            crv = min(max(-CR + Const.sdCR*randn(m,1),0),1);
                            CRv(k+1:k+m) = crv';
                        else
                            crv = CR*ones(m,1);
                        end
                        Mask = Mask & rand(m,D) < repmat(crv,1,D);
                        cand = find(Sub.S(b,:));
                        for j = reshape(find(~any(Mask,2)),1,[])
                            Mask(j,cand(randi(numel(cand)))) = true;
                        end
                    end
                    X2   = PopDec(i2,:);
                    useGuide = b == 2 && gw > 0 && ~isempty(ArcDec);
                    if useGuide
                        Xe = ArcDec(randi(size(ArcDec,1),m,1),:);   % random archived elite
                    end
                    if operator == 2
                        % GA-type: SBX between x^1 and x^2 on the subspace S^b
                        % (variables outside S^b are inherited from x^1); for b^c the
                        % second parent is an archived elite with probability gw
                        if useGuide
                            useE = rand(m,1) < gw;
                            X2(useE,:) = Xe(useE,:);
                        end
                        Y = RACE.SubspaceSBX(X1,X2,Mask,Const.disC(b));
                    else
                        % DE-type: relation-guided differential perturbation, Eq. (III.36);
                        % for b^c an elite-guidance term with weight gw is added
                        Fac = repmat(Sub.F(b,:),m,1);
                        Y   = X1 + Mask.*Fac.*(X2-PopDec(i3,:));
                        if useGuide
                            Y = Y + gw*Mask.*Fac.*(Xe-X1);
                        end
                    end
                    % Low-probability polynomial mutation of unselected variables
                    MutSite = ~Mask & rand(m,D) < Const.pm;
                    Y = RACE.PolynomialMutation(Y,MutSite,Lower,Upper,Const.disM);
                    % Boundary repair
                    Y = min(max(Y,repmat(Lower,m,1)),repmat(Upper,m,1));
                    OffDec(k+1:k+m,:) = Y;
                    Tag(k+1:k+m)      = b;
                    Count = Count + sum(Mask,1);
                    k = k + m;
                end
            end
            Rate = Count/max(1,nOff);   % perturbation rate of each variable
        end

        function [Pool,Fit1,Fit2] = ParentPool(PopObj,PopCon,Info,Label,r,useRegion,revMode,useIobj,Const)
        % Candidates of region r and their tournament fitness (smaller is better)
            if ~useRegion
                Pool = (1:size(PopObj,1))';
                Fit1 = reshape(RACE.SPEA2Fitness(RACE.Normalize(PopObj),PopCon),[],1);
                Fit2 = zeros(numel(Pool),1);
                return;
            end
            Pool = find(Label==r);
            if r <= 2
                % R^F and R^B: SPEA2 fitness within the region
                if r == 1
                    F = RACE.Normalize(PopObj(Pool,:));
                else
                    ObjB = PopObj(Pool,:);
                    if revMode
                        ObjB = -ObjB;
                    end
                    F = [RACE.Normalize(ObjB),Info.CVw(Pool)];
                end
                Fit1 = reshape(RACE.SPEA2Fitness(F,[]),[],1);
            elseif useIobj
                % R^I: SPEA2 fitness on the objectives only
                Fit1 = reshape(RACE.SPEA2Fitness(RACE.Normalize(PopObj(Pool,:)),[]),[],1);
            else
                % R^I: search potential, original manuscript (Iobj = 0)
                P    = RACE.SearchPotential(PopObj,Info.CVw,Pool,Const,revMode);
                Fit1 = -P(:);
            end
            Fit2 = zeros(numel(Pool),1);
        end

        function [i2,i3] = AuxiliaryParents(i1,Pool,n)
            m  = numel(i1);
            i2 = zeros(m,1);
            i3 = zeros(m,1);
            if numel(Pool) >= 3
                Cand = Pool(:);
            else
                Cand = (1:n)';
            end
            for j = 1 : m
                C = Cand(Cand~=i1(j));
                if numel(C) >= 2
                    p     = randperm(numel(C),2);
                    i2(j) = C(p(1));
                    i3(j) = C(p(2));
                elseif numel(C) == 1
                    i2(j) = C(1);
                    i3(j) = i1(j);
                else
                    i2(j) = i1(j);
                    i3(j) = i1(j);
                end
            end
        end

        function Y = SubspaceSBX(X1,X2,Mask,disC)
        % Simulated binary crossover producing one child per pair, applied
        % only to the variables in Mask (same form as PlatEMO's OperatorGAhalf)
            [m,D] = size(X1);
            mu    = rand(m,D);
            beta  = zeros(m,D);
            beta(mu<=0.5) = (2*mu(mu<=0.5)).^(1/(disC+1));
            beta(mu>0.5)  = (2-2*mu(mu>0.5)).^(-1/(disC+1));
            beta  = beta.*(-1).^randi([0,1],m,D);
            beta(~Mask) = 1;
            Y = (X1+X2)/2 + beta.*(X1-X2)/2;
        end

        function Dec = PolynomialMutation(Dec,Site,Lower,Upper,disM)
            m     = size(Dec,1);
            Lower = repmat(Lower,m,1);
            Upper = repmat(Upper,m,1);
            Dec   = min(max(Dec,Lower),Upper);
            mu    = rand(size(Dec));
            temp  = Site & mu<=0.5;
            Dec(temp) = Dec(temp)+(Upper(temp)-Lower(temp)).*((2.*mu(temp)+(1-2.*mu(temp)).*...
                        (1-(Dec(temp)-Lower(temp))./(Upper(temp)-Lower(temp))).^(disM+1)).^(1/(disM+1))-1);
            temp  = Site & mu>0.5;
            Dec(temp) = Dec(temp)+(Upper(temp)-Lower(temp)).*(1-(2.*(1-mu(temp))+2.*(mu(temp)-0.5).*...
                        (1-(Upper(temp)-Dec(temp))./(Upper(temp)-Lower(temp))).^(disM+1)).^(1/(disM+1)));
        end

        %% ================= Utilities =================
        function C = SpearmanAbs(X,Y)
        % |Spearman rank correlation| between every column of X and of Y
            ZX = RACE.Standardize(RACE.TiedRank(X));
            ZY = RACE.Standardize(RACE.TiedRank(Y));
            C  = min(1,abs(ZX'*ZY));
        end

        function C = PearsonAbs(X,Y)
        % |Pearson correlation| between every column of X and of Y (ablation)
            ZX = RACE.Standardize(X);
            ZY = RACE.Standardize(Y);
            C  = min(1,abs(ZX'*ZY));
        end

        function C = MutualInfo(X,Y,K)
        % Normalized mutual information between every column of X and of Y
        % (relation-measure ablation). Each column is discretized into K
        % equal-frequency bins on its ranks (so the estimate is invariant to
        % monotone transformations, like Spearman), the plug-in MI is computed
        % from the K-by-K joint histogram and divided by log(K), so that
        % C lies in [0,1]. Constant columns give zero.
            if nargin < 3
                K = 8;
            end
            n  = size(X,1);
            BX = RACE.RankBins(X,K);
            BY = RACE.RankBins(Y,K);
            C  = zeros(size(X,2),size(Y,2));
            for j = 1 : size(Y,2)
                by = BY(:,j);
                if all(by==by(1))
                    continue;
                end
                py = accumarray(by,1,[K 1])/n;
                for i = 1 : size(X,2)
                    bx = BX(:,i);
                    if all(bx==bx(1))
                        continue;
                    end
                    pxy = accumarray([bx,by],1,[K K])/n;
                    px  = sum(pxy,2);
                    nz  = pxy > 0;
                    PP  = px*py';
                    C(i,j) = sum(pxy(nz).*log(pxy(nz)./PP(nz)))/log(K);
                end
            end
            C = min(1,max(0,C));
        end

        function B = RankBins(X,K)
        % Equal-frequency bin index (1..K) of every entry, computed from tied ranks
            n = size(X,1);
            B = min(K,max(1,ceil(RACE.TiedRank(X)*K/n)));
        end

        function R = TiedRank(X)
        % Column-wise ranks, ties receive their average rank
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
        % Zero mean, unit norm columns; constant columns become zero
            Z   = R - repmat(mean(R,1),size(R,1),1);
            nrm = sqrt(sum(Z.^2,1));
            Z(:,nrm<1e-12) = 0;
            nrm(nrm<1e-12) = 1;
            Z   = Z./repmat(nrm,size(Z,1),1);
        end

        function q = Quantile(x,p)
        % p-th quantile with linear interpolation (no toolbox needed)
            x = sort(x(:));
            n = numel(x);
            if n == 0
                q = 0;
                return;
            end
            pos = 1 + (n-1)*p;
            lo  = floor(pos);
            hi  = ceil(pos);
            q   = x(lo) + (pos-lo)*(x(hi)-x(lo));
        end

        function X = Normalize(X)
        % Column-wise min-max normalization; constant columns become zero
            if isempty(X)
                return;
            end
            xmin = min(X,[],1);
            rng_ = max(X,[],1) - xmin;
            rng_(rng_<=0) = inf;
            X = (X-repmat(xmin,size(X,1),1))./repmat(rng_,size(X,1),1);
        end

        function n = LargestRemainder(total,w)
        % Split integer total proportionally to w (largest remainder method)
            w = w(:)';
            if total <= 0 || sum(w) <= 0
                n = zeros(size(w));
                return;
            end
            x = total*w/sum(w);
            n = floor(x);
            rest = total - sum(n);
            [~,order] = sort(x-n,'descend');
            n(order(1:rest)) = n(order(1:rest)) + 1;
        end

        function b = Bound(b,D)
            if isscalar(b)
                b = repmat(b,1,D);
            else
                b = reshape(b,1,[]);
            end
        end
    end
end
