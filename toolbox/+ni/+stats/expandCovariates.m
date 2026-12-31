function Y = expandCovariates (X, arg)
	%NI.STATS.EXPANDCOVARIATES   Expand a set of covariates by adding derivative and power terms
	%
	%  Y = ni.stats.expandCovariates(X, 'power', P, 'derivatives', D) expands
	%  a matrix of covariates X by adding columns pertaining to derivative
	%  and power terms. P is the maximum exponent of the power terms (e.g.,
	%  2 means adding a quadratic component, 3 a quadrating and a cubic
	%  component, etc.). D is the maximum order of the derivative terms
	%  (e.g., 1 adds the first-order derivative, 2 adds the first- and the
	%  second-order derivatives, etc.). The expanded covariate matrix is
	%  returned as Y.

	arguments
		X(:,:)					double {mustBeFinite}
		arg.power(1,1)			double {mustBeInteger, mustBePositive} = 1
		arg.derivatives(1,1)	double {mustBeInteger, mustBeNonnegative} = 0
	end

	Y = X;
	Y = [Y, compute_powers(X, arg.power)];
	for i=1:arg.derivatives
		X = compute_derivative(X);
		Y = [Y, X, compute_powers(X, arg.power)]; %#ok<AGROW>
	end
end

function y = compute_powers (x, power)
	if power < 2
		y = zeros(size(x,1), 0);
	else
		y = x - mean(x, 1);
		y = y ./ max(eps, max(abs(y),[],1));
		y = y .^ (2:power);
	end
end

function y = compute_derivative (x)
	y = convn(cat(1, x(1,:), x, x(end,:)), [1;0;-1], 'valid');
end
