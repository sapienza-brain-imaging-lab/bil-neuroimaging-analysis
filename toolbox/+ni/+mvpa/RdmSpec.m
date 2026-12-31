classdef RdmSpec < ni.mvpa.RdmOptions
	properties (Access = public)
		numObservations(1,1)	double {mustBeInteger, mustBePositive} = 1
		numLabels(1,1)			double {mustBeInteger, mustBePositive} = 1
		numFolds(1,1)			double {mustBeInteger, mustBePositive} = 1
		numPatterns(1,1)		double {mustBeInteger, mustBePositive} = 1
		patternType(1,1)		string
		labels(:,1)				string
	end
end