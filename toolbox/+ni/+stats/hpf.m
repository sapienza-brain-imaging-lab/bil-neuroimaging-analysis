function [C, period] = hpf (cutoff, n, rt)
	%HPF     Generate discrete cosine transform for high-pass filter
	%
	%  C = NI.STATS.HPF(CUTOFF_PERIOD, SAMPLE_INTERVAL, N) generates a
	%  matrix of N rows containing basis functions of a one dimensional
	%  discrete cosine transform for periods above CUTOFF_PERIOD s (i.e, 
	%  frequencies below 1 / CUTOFF_PERIOD Hz), assuming a sampling 
	%  interval of SAMPLE_INTERVAL s.
	%
	%  [C, PERIOD] = NI.STATS.HPF(...) also returns a vector corresponding
	%  to the period of each column in C.
	%
	%  The matrix C, passed as the NOISE parameter to the NI.STATS.DENOISE
	%  function, effectively acts as a high-pass filter.
	
	arguments
		cutoff(1,1)	double {mustBeReal, mustBeFinite, mustBePositive}
		n(1,1)		double {mustBeInteger, mustBePositive}
		rt(1,1)		double {mustBeReal, mustBeFinite, mustBePositive}
	end
	
	c = fix(2 * n * rt / cutoff);
	k = 1:c;
	C = sqrt(2/n) .* cos(pi .* (2*(1:n)'-1) .* k ./ (2*n));
	period = 2 * n * rt ./ k;
end
