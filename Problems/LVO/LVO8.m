classdef LVO8 < PROBLEM
% <2022> <multi/many> <real> <large/none> <constrained>
% LVO8 (named LYO8 in the original paper)
% Discrete PF with deceptive infeasible regions below the PF
%
%------------------------------- Reference --------------------------------
% J. Yuan, H.-L. Liu, and Z. He. A constrained multi-objective
% evolutionary algorithm using valuable infeasible solutions. Swarm and
% Evolutionary Computation, 2022, 68: 101020.
%------------------------------- Copyright --------------------------------
% This implementation follows the PlatEMO problem interface and is intended
% for academic research. Publications using PlatEMO should acknowledge the
% platform and cite its reference.
%--------------------------------------------------------------------------

    methods
        %% Default settings of the problem
        function Setting(obj)
            if isempty(obj.M); obj.M = 3; end
            if obj.M < 2
                error('LVO8:InvalidM','The number of objectives M must be at least 2.');
            end
            if isempty(obj.D); obj.D = obj.M + 5; end
            if obj.D < obj.M
                error('LVO8:InvalidD','The number of variables D must satisfy D >= M.');
            end
            obj.lower    = zeros(1,obj.D);
            obj.upper    = ones(1,obj.D);
            obj.encoding = ones(1,obj.D);
        end

        %% Calculate objective values and constraint violations
        function Population = Evaluation(obj,varargin)
            X = varargin{1};
            X = max(min(X,repmat(obj.upper,size(X,1),1)), ...
                    repmat(obj.lower,size(X,1),1));
            N = size(X,1);
            M = obj.M;

            alpha = 0;
            beta  = -1;
            q     = 2*(1:M)/(M+1);
            a     = 10*ones(1,M);
            b     = ones(1,M);

            % Shape functions s_i(x), i=1,...,M.
            S = zeros(N,M);
            S(:,1) = prod(X(:,1:M-1).^q(1),2);
            for i = 2:M
                if M-i >= 1
                    S(:,i) = prod(X(:,1:M-i).^q(i),2).* ...
                             (1-X(:,M-i+1)).^q(i);
                else
                    S(:,i) = (1-X(:,1)).^q(i);
                end
            end

            % Distance functions g_2(x) and g_1(x).
            Y  = X(:,M:end) - 0.5;
            g2 = 50*(obj.D-M+1 + sum(Y.^2-cos(20*pi*Y),2));
            if beta == -1
                % The published beta=-1 definition is singular at g2=0.
                % This lower bound prevents NaN/Inf propagation in MATLAB.
                g2 = max(g2,1e-12);
            end
            g1 = 50^((1-beta)/2)*(g2.^beta).*(1+alpha*X(:,1));
            PopObj = repmat(1+g1,1,M).*S;

            % Constraint boundary functions phi(a,F) and phi(a+b,F).
            k     = max(4,15-M);
            phiA  = floor(sum(PopObj./repmat(a,N,1),2)*k) - k;
            phiAB = floor(sum(PopObj./repmat(a+b,N,1),2)*k) - k;

            % Periodic constraint coordinates psi_1 and psi_2.
            sumSq = sum(PopObj.^2,2);
            d1    = sqrt(4*sumSq);
            d2    = sqrt(min(repmat(16*sumSq,1,M)-15*PopObj.^2,[],2));
            psi1  = min(d1,d2);
            sumF = max(sum(PopObj,2),realmin);
            psi2 = M/(M-1)*max(PopObj./repmat(sumF,1,M)-1/M,[],2);

            p1    = 1;
            p2    = 10;
            tau   = 0.2;
            eta   = 6;
            gamma = 0.01;
            ell   = sin(0.5*pi*sqrt(gamma))^2;
            h1    = max(sign(phiA.*phiAB),0);

            % PlatEMO regards a constraint as feasible when it is <= 0.
            % The paper writes c0=sign(phi)>=0, hence -sign(phi)<=0 here.
            PopCon = [-sign(phiA), ...
                      p1*h1.*(sin(pi*psi1/tau).^2-ell), ...
                      p2*h1.*(sin(pi*eta*psi2).^2-ell)];

            Population = SOLUTION(X,PopObj,PopCon,varargin{2:end});
            obj.FE = obj.FE + length(Population);
        end

        %% Generate points on the true constrained Pareto front
        function R = GetOptimum(obj,N)
            M = obj.M;
            k = max(4,15-M);
            a = 10*ones(1,M);
            % All weak integer compositions r_1+...+r_M=k.
            separators = nchoosek(1:k+M-1,M-1);
            counts = diff([zeros(size(separators,1),1),separators, ...
                           repmat(k+M,size(separators,1),1)],1,2)-1;
            R = counts/k.*repmat(a,size(counts,1),1);
        end

        %% Generate the Pareto-front image
        function R = GetPF(obj)
            if obj.M == 2
                R = obj.GetOptimum(1000);
            else
                % For M>=3, PlatEMO will display obj.optimum as a point cloud.
                R = [];
            end
        end
    end
end
