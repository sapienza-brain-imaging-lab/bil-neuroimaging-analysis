classdef FmriGlmOptions < ni.glm.GlmOptions
	properties (Access = public)
		scanSpecificEffects(1,1)	logical = true
		lowPassFilter(1,1)			double {mustBeNonnegative} = 0
		highPassFilter(1,1)			double {mustBeNonnegative} = 128
		icaDenoising(1,1)			string {mustBeMember(icaDenoising, ["none","aggressive","nonaggressive"])} = "none"
		microtimeResolution(1,1)	double {mustBeInteger, mustBePositive} = 16
		microtimeOnset(1,1)			double {mustBeInteger, mustBePositive} = 9
	end
	
	methods
		function this = FmriGlmOptions (options, arg)
			arguments
				options		ni.glm.fmri.FmriGlmOptions {mustBeScalarOrEmpty} = ni.glm.fmri.FmriGlmOptions.empty
				arg.?ni.glm.fmri.FmriGlmOptions
			end
			
			if ~isempty(options)
				this = options;
			end
			fn = fieldnames(arg);
			for i=1:length(fn)
				this.(fn{i}) = arg.(fn{i});
			end
		end
	end
end
