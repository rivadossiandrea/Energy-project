function Sm = fg_build_sampler(P, dt, M, opts)
% FG_BUILD_SAMPLER  Build the FGMC sampler for the innovation Z_dt (Algorithms 1 and 2, BM p.6-8).
%   Steps: CF -> CDF by FFT (two shifts a<0 / a>0 for the two halves of the grid)
%          -> largest strictly-increasing set of values in (0,1) -> interpolation of the inverse
%          -> exponential tails.
%   opts (all optional): .h (step, default rule of BM p.10 sect. 5.3), .fa (a = +-fa*p/2, default 0.9),
%                        .interp ('pchip' default | 'spline'), .tailright ('log1m' default | 'paper')
if nargin < 4, opts = struct(); end
if ~isfield(opts,'fa'),        opts.fa = 0.9; end
if ~isfield(opts,'interp'),    opts.interp = 'pchip'; end % We tried spline but Matlab gave us this result: 
                                                          % Warning: Matrix is close to singular or badly scaled. Results may be
                                                          % inaccurate. RCOND =  9.181082e-27. 
if ~isfield(opts,'tailright'), opts.tailright = 'log1m'; end
if ~isfield(opts,'hrule'),     opts.hrule = 'paper'; end
if ~isfield(opts,'epsT'),      opts.epsT = 1e-12; end
N  = 2^M;
FA = fg_isFA(P);
[pp, pm] = fg_strip(P);
% We build the CF depending on what process we are facing 
if FA
    Lam = fg_lambda(P, dt);
    phi = @(u) (exp(fg_logcf(u,dt,P) + Lam) - 1) / (exp(Lam) - 1);    % conditional CF, BM p.7 (19)
else
    Lam = 0;
    phi = @(u) exp(fg_logcf(u,dt,P));
end
% We choose the shifts (recall: pp is the upper extreme of the strip, pm
% the lower one
ap = opts.fa*pp/2;  an = -opts.fa*pm/2;
% integration step h
if isfield(opts,'h') && ~isempty(opts.h)
    h = opts.h;
else
    [ell, om] = fg_decay(P, dt); % l is the constant of the decay while omega is the parameter which describes the kind of decay
    if FA, h = 0.01;
    else,  hpaper = max((2*pi*ap/(ell*N^om))^(1/(om+1)), 0.01); % given by the paper p10, 5.3 BM
    end
    switch opts.hrule
        case 'paper'
            if ~FA
                h = hpaper;
            end
        case 'halfwidth'
            % Fix for small time steps (point (vi)).  The half-width of the x-grid is pi/h.  Both the tail mass
            % beyond it, exp(-p pi/h), and the aliasing (discretisation) error exp(-2 a pi/h) are <= epsT when
            %     pi/h >= ln(1/epsT)/(fa p)      (a = fa p/2),   i.e.   h <= hW = pi fa p / ln(1/epsT).
            % The paper's rule only balances truncation and discretisation of the CDF; when dt is small ell is tiny
            % and the rule returns an h that is too large (grid narrower than the tails).  For FA the fixed 1% is
            % too small (dx = 2 pi/(N h) is larger than the scale of the law).
            hW = pi*opts.fa*min(pp,pm)/log(1/opts.epsT);
            if FA, h = hW; else, h = min(hpaper, hW); end
        otherwise
            error('unknown hrule');
    end
end
[x , Pn] = fg_cdf_fft(phi, an, h, M); % returns the grip where the CDF is computed and the values of the CDF with neg. shift --> P_n(x) = CDF with neg. shift
[~, Pp ] = fg_cdf_fft(phi, ap, h, M); % same with pos. shift 
Pc = Pn; r = (x >= 0); Pc(r) = Pp(r); % built the P
% largest consecutive set where Phat is in (0,1) and strictly increasing
ok   = (Pc > 0) & (Pc < 1); % a CDF is defined from 0 to 1
step = ok(1:end-1) & ok(2:end) & (diff(Pc) > 0); % increasing function
d    = diff([0; step(:); 0]);
st   = find(d == 1); en = find(d == -1) - 1; % start and end
% +1 --> starts a block of valid values
% -1 --> finishes a block of valid values
% 0 --> inside the block or outside


[~, im] = max(en - st); % longest block
ib = st(im); ie = en(im) + 1;
xin = x(ib:ie); Pin = Pc(ib:ie); % now we have a x_in and P_in


%These commands were used in order to understand what interpolation method 
%was the best.

%dp = diff(Pin);

%fprintf('Min spacing: %.3e\n', min(dp));
%fprintf('Max spacing: %.3e\n', max(dp));
%fprintf('Ratio max/min: %.3e\n', max(dp)/min(dp));



% tails
xb = xin(1); xe = xin(end); Pb = Pin(1); Pe = Pin(end); %extremes of the grid and the CDF
lm = (log(Pin(2)) - log(Pin(1))) / (xin(2) - xin(1)); % slope in a logarithmic scale
switch opts.tailright
    case 'paper'
        lp = (log(Pin(end)) - log(Pin(end-1))) / (xin(end) - xin(end-1));
    otherwise
        lp = (log(1-Pin(end-1)) - log(1-Pin(end))) / (xin(end) - xin(end-1)); % slope of log(1-F(x))
end
Sm.model = P.model; Sm.dt = dt; Sm.FA = FA; Sm.Lam = Lam; Sm.h = h; Sm.M = M;
Sm.xin = xin; Sm.Pin = Pin; Sm.xb = xb; Sm.xe = xe; Sm.Pmin = Pb; Sm.Pmax = Pe;
Sm.lm = lm; Sm.lp = lp;               % slopes of the tails
Sm.tailmass = max(Pb, 1-Pe);          % rule of thumb of BM p.10: should be <= 1e-4
Sm.nvalid = numel(xin);
if strcmp(opts.interp,'spline'), Sm.pp = spline(Pin, xin); else, Sm.pp = pchip(Pin, xin); end
end
