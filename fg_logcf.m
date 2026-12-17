function Psi = fg_logcf(u, dt, P)
% FG_LOGCF  Log-characteristic function Psi_Z(u,dt) of the OU innovation Z_dt.
%   OU-NTS : Psi_Z = int_0^dt psi_X(u e^{-b s}) ds           (BM p.4 (5), p.19 (B.3))
%            evaluated with Gauss-Legendre quadrature in s: number of nodes doubled until convergence.
%   NTS-OU : Psi_Z = psi_X(u) - psi_X(u e^{-b dt})            (BM p.5 (8), p.19 (B.4))
%   GAUSS  : Psi_Z = -u^2 sigma^2 (1-e^{-2 b dt})/(4 b)       (BM p.2 (2))

sz = size(u);
switch P.model
    case 'GAUSS'
        Psi = -0.5*u.^2 * P.sigma^2*(1-exp(-2*P.b*dt))/(2*P.b);
    case 'NTSOU'
        Psi = fg_psiNTS(u,P) - fg_psiNTS(u*exp(-P.b*dt),P);

    case 'OUNTS'

    nq = 50;
    % Initial number of Gauss-Legendre quadrature nodes.
    % The numerical integration starts with 50 nodes.

    nq_max = 800;
    % Maximum number of quadrature nodes allowed.
    % This prevents the loop from running indefinitely
    % if the required tolerance is never reached.
    % 50->100->200->400->800

    tol_GL = 1e-12;
    % Tolerance used to check numerical convergence

    uc = u(:);
    % Converts u into a column vector, regardless of its
    % original dimensions.
    % The colon operator (:) selects all elements.

    Psi_old = [];
    % Initializes Psi_old as an empty array.
    % It will store the previous integration result,
    % which will be compared with the current one.

    blk = 8192;
    % Maximum number of frequencies processed simultaneously.
    % Splitting the computation into blocks helps reduce
    % memory usage.

    while true
    % Starts an infinite loop.
    % The loop will be terminated explicitly using break
    % when the tolerance is satisfied or nq_max is reached.

        [xg, wg] = fg_gl(nq);
        % Calls the fg_gl function, which returns:
        % xg = Gauss-Legendre nodes in the interval [-1,1];
        % wg = corresponding quadrature weights.
        % The number of nodes is nq.

        s = 0.5*dt*(xg+1);
        % Transforms the Gauss-Legendre nodes from [-1,1]
        % to the integration interval [0,dt].
        % This transformation is required because the
        % characteristic exponent is integrated over [0,dt].

        ws = 0.5*dt*wg;
        % Transforms the Gauss-Legendre weights accordingly.
        % The factor dt/2 comes from the change of variables
        % used to map [-1,1] onto [0,dt].

        Psi = zeros(numel(uc),1);
        % Creates a column vector filled with zeros.
        % numel(uc) returns the total number of elements in uc.
        % This vector will store the integration results
        % for all the frequencies.

        for i0 = 1:blk:numel(uc)
        % Starts a loop that processes uc in separate blocks.
        % i0 takes the values 1, 8193, 16385, ...
        % until all frequencies have been processed.

            i1 = min(i0+blk-1, numel(uc));
            % Computes the last index of the current block.
            % min selects the smaller value between:
            % i0+blk-1, the theoretical end of the block;
            % numel(uc), the last available element.
            % This also handles the final block if it is smaller.

            U = uc(i0:i1)*exp(-P.b*s.');
            % Constructs the matrix of arguments of the integrand.
            %
            % uc(i0:i1) contains the frequencies in the current block.
            % s.' is the transpose of s, producing a row vector.
            % exp(-P.b*s.') computes the exponential decay
            % exp(-b*s) at the quadrature nodes.
            %
            % Multiplying a column vector by a row vector
            % produces a matrix:
            % rows = frequencies u;
            % columns = Gauss-Legendre nodes.

            Psi(i0:i1) = fg_psiNTS(U,P)*ws;
            % Evaluates fg_psiNTS at every element of matrix U.
            %
            % Multiplication by ws computes the weighted sum
            % of the integrand values using Gauss-Legendre quadrature.
            %
            % The result is one value of Psi for each frequency
            % in the current block, stored in the vector Psi.

        end
        % End of the loop over frequency blocks.

        if ~isempty(Psi_old)
        % Checks whether Psi_old is not empty.
        % ~ means NOT, while isempty returns true
        % if an array is empty.
        % The comparison can only be performed from the second
        % iteration onwards, when a previous result exists.
            ok = isfinite(Psi) & isfinite(Psi_old);
            % overflow --> ignore
            if ~any(ok), break; end  % nothing finite to converge: exp(Psi) = 0 anyway
            err_GL = max(abs(Psi(ok) - Psi_old(ok)));            % Computes the absolute difference between the two
            % quadrature approximations.
            % abs calculates the absolute value element by element.
            % max selects the largest difference.
            % Therefore, this is the maximum difference between
            % the current and previous integration results.

            if err_GL <= tol_GL*max(1, max(abs(Psi(ok))))
            % Checks whether the maximum difference between
            % the two approximations is smaller than or equal
            % to the prescribed tolerance.

                break;
                % Immediately terminates the while loop.
                % The numerical approximation is considered
                % sufficiently converged, and the current Psi is kept.

            end
            % End of the tolerance check.

        end
        % End of the check for the existence of Psi_old.

        if nq >= nq_max
        % Checks whether the maximum allowed number
        % of quadrature nodes has been reached. Tolerance not reached

            break;
            % Terminates the loop to prevent further iterations.
            % The latest approximation is retained, even if
            % the prescribed tolerance has not been achieved.

        end
        % End of the maximum-node check.

        Psi_old = Psi;
        % Stores the current result so that it can be compared
        % with the result obtained in the next iteration.

        nq = 2*nq;
        % Doubles the number of Gauss-Legendre nodes.
        % The sequence is:
        % 50 -> 100 -> 200 -> 400 -> 800.

    end
    % End of the while loop.

    Psi = reshape(Psi, sz);
    % Restores Psi to the original dimensions of u.
    % sz contains the original dimensions of the array u.
    % reshape changes the array dimensions without changing
    % the total number of elements.

    otherwise
        error('unknown model');
end
end
