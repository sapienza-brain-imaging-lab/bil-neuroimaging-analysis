function cov_mat = estimateCovariance(residuals, options)
	% Estimates a covariance matrix from residuals. Allows for shrinkage estimates.
	%
	% Args:
	%   residuals: n_residuals x n_channels matrix or cell array of matrices
	%   dof: degrees of freedom for covariance estimation
	%        (default: n_res - 1)
	%   method: which estimate to use:
	%           'diag': univariate noise normalizer (diagonal matrix)
	%           'full': sample covariance without shrinkage
	%           'shrinkage_eye': shrinks towards multiple of identity
	%           'shrinkage_diag': shrinks towards diagonal (default)
	%
	% Returns:
	%   cov_mat: covariance matrix or cell array of covariance matrices

	arguments
		residuals(:,:)		double {mustBeReal, mustBeFinite}
		options.df(1,1)	double {mustBeReal, mustBeFinite, mustBePositive}
		options.method(1,1)	string {mustBeMember(options.method, ["diag", "full", "shrinkage_eye", "shrinkage_diag"])} = "shrinkage_diag"
	end

	residuals = residuals - mean(residuals, 1);
	if ~isfield(options, 'df')
		options.df = size(residuals, 1) - 1;
	end

	% Select estimation method
	switch options.method
		case "shrinkage_eye"
			cov_mat = covariance_eye(residuals, options.df);
		case "shrinkage_diag"
			cov_mat = covariance_diag(residuals, options.df);
		case "diag"
			cov_mat = variance_diag(residuals, options.df);
		case "full"
			cov_mat = covariance_full(residuals, options.df);
	end
end

function var_mat = variance_diag(matrix, dof)
	% Returns diagonal matrix of variances

	% sum of squares per channel
	var_vec = sum(matrix .* matrix, 1) / dof;
	var_mat = diag(var_vec);
end

function cov_mat = covariance_full(matrix, dof)
	% Computes sample covariance matrix (full, no shrinkage)
	% matrix should be demeaned before calling this

	cov_mat = (matrix' * matrix) / dof;
end

function cov_mat = covariance_eye(matrix, dof)
	% Ledoit-Wolf shrinkage towards multiple of identity
	% Reference: Ledoit and Wolfe (2004)

	n_samples = size(matrix, 1);
	n_channels = size(matrix, 2);

	% Compute sum of outer products
	s_sum = zeros(n_channels, n_channels);
	s2_sum = zeros(n_channels, n_channels);

	for i = 1:n_samples
		xt_x = matrix(i, :)' * matrix(i, :);
		s_sum = s_sum + xt_x;
		s2_sum = s2_sum + xt_x .^2;
	end

	s = s_sum / n_samples;
	b2 = sum(sum(s2_sum / n_samples - s .* s)) / n_samples;

	% Calculate shrinkage parameters
	m = trace(s) / n_channels;
	d2 = sum(sum((s - m * eye(n_channels)) .^2));
	b2 = min(d2, b2);

	% Shrink covariance matrix
	if d2 > 0
		alpha = b2 / d2;
	else
		alpha = 1;
	end

	cov_mat = alpha * m * eye(n_channels) + (1 - alpha) * s;

	% Correction for degrees of freedom
	cov_mat = cov_mat * n_samples / dof;
end

function cov_mat = covariance_diag(matrix, dof)
	% Ledoit-Strimmer shrinkage towards diagonal
	% Reference: Schäfer & Strimmer (2005)

	n_samples = size(matrix, 1);
	n_channels = size(matrix, 2);

	% Compute sum of outer products
	s_sum = zeros(n_channels, n_channels);
	s2_sum = zeros(n_channels, n_channels);

	for i = 1:n_samples
		xt_x = matrix(i, :)' * matrix(i, :);
		s_sum = s_sum + xt_x;
		s2_sum = s2_sum + xt_x .^2;
	end

	s = s_sum / dof;
	var = diag(s);
	std = sqrt(var);

	% Normalize by std
	s_mean = s_sum ./ (std * std') / (n_samples - 1);
	s2_mean = s2_sum ./ (var * var') / (n_samples - 1);

	% Variance of sample correlations
	var_hat = (n_samples / dof^2) * (s2_mean - s_mean .^2);

	% Shrinkage intensity
	mask = ~eye(n_channels, 'logical');
	lamb = sum(sum(var_hat(mask))) / sum(sum(s_mean(mask).^2));
	lamb = max(min(lamb, 1), 0);

	% Apply shrinkage
	scaling = eye(n_channels) + (1 - lamb) * mask;
	cov_mat = s .* scaling;
end