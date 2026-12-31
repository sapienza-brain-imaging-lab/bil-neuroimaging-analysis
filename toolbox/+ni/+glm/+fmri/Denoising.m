classdef Denoising
	properties (Access = public, Dependent)
		noiseComponent(:,:)		double {mustBeReal, mustBeFinite}
		signalComponent(:,:)	double {mustBeReal, mustBeFinite}
	end
	
	properties (Access = private)
		prNumRows(1,1)			double {mustBeInteger, mustBeNonnegative} = 0
		prNoise					= []
		prSignal				= []
	end
	
	methods
		function this = Denoising (noise, signal)
			if nargin == 2
				this.prNumRows = size(noise,1);
				this.noiseComponent = noise;
				this.signalComponent = signal;
			end
		end
		
		function v = get.noiseComponent (this)
			v = this.prNoise;
		end
		
		function this = set.noiseComponent (this, v)
			if isempty(v)
				v = zeros(this.prNumRows,0);
			else
				assert(size(v,1) == this.prNumRows, 'Matrix dimensions must agree.');
			end
			this.prNoise = v;
		end
		
		function v = get.signalComponent (this)
			v = this.prSignal;
		end
		
		function this = set.signalComponent (this, v)
			if isempty(v)
				v = zeros(this.prNumRows,0);
			else
				assert(size(v,1) == this.prNumRows, 'Matrix dimensions must agree.');
			end
			this.prSignal = v;
		end
	end
end
	