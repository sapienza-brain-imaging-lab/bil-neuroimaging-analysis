function [F, effect, df] = repeatedAnova (value, covariance, group)
	% REPEATEDANOVA   ANOVA with repeated measures and a known covariance
	%
	% [F, EFFECT, DF] = REPEATEDANOVA(VALUE, COVARIANCE) tests whether any
	% measure differs from zero. VALUE is a subjects x measures x nodes array.
	% COVARIANCE is the covariance of the measures, up to a scaling factor.
	% EFFECT is the sum of squares explained by the effect.
	%
	% [F, EFFECT, DF] = REPEATEDANOVA(VALUE, COVARIANCE, GROUP) tests whether
	% any measure differs between groups. GROUP is a subjects x groups logical
	% matrix.

	arguments
		value(:,:,:)	double
		covariance(:,:)	double
		group			= []
	end

	[n, k, m] = size(value);
	if isempty(group)
		X  = ones(n, 1);
		X0 = zeros(n, 1);
	else
		X  = double(group);
		X0 = ones(n, 1);
	end

	% Make measures independent, with the same variance
	W = inv(chol(covariance))';
	value = kron(W, eye(n)) * reshape(value, n*k, m);

	error = sumOfSquares(kron(W, X), value);
	effect = sumOfSquares(kron(W, X0), value) - error;
	df = k * [rank(X) - rank(X0), n - rank(X)];
	F = (effect ./ df(1)) ./ (error ./ df(2));
end

function ss = sumOfSquares (X, data)
	% Residuals of a linear model
	ss = sum((data - X * pinv(X) * data).^2, 1);
end
