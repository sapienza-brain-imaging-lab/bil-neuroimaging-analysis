function [score, coeff, variance] = pca (y)
	% PCA                 Principal component analysis
	%
	% Usage:
	%   [SCORE, COEFF, VARIANCE] = ni.stats.pca(Y);
	%
	% Y = matrix of M rows (observations) by N columns (voxels/features)
	%
	% SCORE = matrix of M-by-N principal component scores. This is a
	% representation of Y in the principal component space.
	%
	% COEFF = matrix of N-by-N principal component coefficients (loadings).
	% Each column contains coefficients for one principal component.
	%
	% VARIANCE = proportion of variance explained by components
	
	arguments
		y(:,:)		double {mustBeReal, mustBeFinite}
	end
	
	[m,n] = size(y);
	[U, sigma, coeff] = svd(y, 'econ');
	if n == 1     % sigma might have only 1 row
		sigma = sigma(1);
	else
		sigma = diag(sigma);
	end
	
	score = U .* sigma';
	d = sign(sum(coeff));
	score = score .* d;
	coeff = coeff .* d;
	
	%score = score .* sqrt(sigma/n);

	variance = sigma.^2./m;
	variance = variance ./ sum(variance);
end

