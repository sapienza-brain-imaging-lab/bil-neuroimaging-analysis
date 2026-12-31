classdef (HandleCompatible) FmriGlmSpec < mixin.serializable & mixin.comparable
	properties
		basisFunction(1,1)	ni.glm.bf.BasisFunction = ni.glm.bf.CanonicalHRF
		model(1,1)			ni.glm.fmri.ParadigmOptions = ni.glm.fmri.ParadigmOptions
		options(1,1)		ni.glm.fmri.FmriGlmOptions = ni.glm.fmri.FmriGlmOptions
		contrasts(1,1)		struct = struct
		seeds(1,:)			ni.region.Region = ni.region.Region.empty
	end

	methods
		function this = FmriGlmSpec(model, options, marg, oarg, arg)
			arguments
				model					ni.glm.fmri.ParadigmOptions {mustBeScalarOrEmpty} = ni.glm.fmri.ParadigmOptions.empty
				options					ni.glm.fmri.FmriGlmOptions = ni.glm.fmri.FmriGlmOptions
				marg.trialTypeColumn(1,:)		string {mustBeNonzeroLengthText}
				marg.includeConditions(1,:)		string
				marg.excludeConditions(1,:)		string
				marg.conditionsOfInterest(1,:)	string
				marg.includeParameters(1,:)		string
				marg.includeRegressors(1,:)		string
				marg.includeConfounds(1,:)		string
				marg.globalSignal(1,:)			string {mustBeMember(marg.globalSignal, ["global","csf","white_matter","derivative1","power2"])}
				marg.motionParameters(1,:)		string {mustBeMember(marg.motionParameters, ["simple","derivative1","power2"])}
				marg.compcorType(1,1)			string {mustBeMember(marg.compcorType, ["temporal","anatomical"])}
				marg.compcorNum(1,1)			double {mustBeInteger, mustBeNonnegative}
				marg.customizeProtocol			{mustBeFunction}
				oarg.?ni.glm.fmri.FmriGlmOptions
				arg.contrasts(1,1)				struct = struct
				arg.basisFunction(1,1)			ni.glm.bf.BasisFunction = ni.glm.bf.CanonicalHRF
			end

			marg = namedargs2cell(marg);
			this.model = ni.glm.fmri.ParadigmOptions(model, marg{:});

			oarg = namedargs2cell(oarg);
			this.options = ni.glm.fmri.FmriGlmOptions(options, oarg{:});

			ni.glm.contrast.define(arg.contrasts);
			this.contrasts = arg.contrasts;
			this.basisFunction = arg.basisFunction;
		end

		function G = glm (this, data, structure)
			arguments
				this(1,1)		ni.glm.fmri.FmriGlmSpec
				data(1,:)		ni.types.Dataset
				structure(1,:)	ni.types.Dataset = ni.reference.dataset.Map.empty
			end

			if ~all(isTimeSeries(data))
				error('Input data must be a time series.');
			end
			if ~all(isMap(structure))
				error('Structure data must be maps.');
			end
			data = getReference(data);

			paradigm = ni.glm.fmri.Paradigm([data.protocol], this.model);
			for i=1:length(paradigm.condition)
				paradigm.condition(i).basisFunction = this.basisFunction;
			end
			paradigm.contrast = ni.glm.contrast.define(this.contrasts);
			G = ni.glm.fmri.FmriGlm(paradigm, data, this.options);
			G.structure = getReference(structure);
		end
	end
end