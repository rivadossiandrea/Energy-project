function P = fg_params(model, alpha, theta)
% FG_PARAMS  Parameter struct for the Levy-driven OU processes of the project.
%   model : 'OUNTS' (NTS driver) | 'NTSOU' (NTS stationary law) | 'GAUSS' (dL = sigma dW)
%   alpha : NTS stability index (ignored for 'GAUSS')
%   theta : NTS skewness parameter (default 0)
if nargin < 2, alpha = 0.8; end     % If alpha is not provided, its default value is set to 0.8.
if nargin < 3, theta = 0; end       % If theta is not provided, its default value is set to 0.
P.model = upper(model);
P.b     = 0.2162;           % parameters given by the text 
P.sigma = 0.201;
P.kappa = 0.256;
P.theta = theta;
P.alpha = alpha;
if strcmp(P.model,'NTSOU') && alpha < 0
    error('NTS-OU is defined only for alpha >= 0 (BM p.21, Lemma D.3).');
end
end
