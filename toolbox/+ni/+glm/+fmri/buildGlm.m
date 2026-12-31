function G = buildGlm (this, paradigmOptions, glmOptions, parg, arg, oarg)
	%BUILDGLM Content of the GLM method of time series

	arguments
		this(1,:)						ni.reference.dataset.TimeSeries
		paradigmOptions					ni.glm.fmri.ParadigmOptions {mustBeScalarOrEmpty} = ni.glm.fmri.ParadigmOptions.empty
		glmOptions						ni.glm.fmri.FmriGlmOptions = ni.glm.fmri.FmriGlmOptions
		parg.trialTypeColumn(1,:)		string {mustBeNonzeroLengthText}
		parg.includeConditions(1,:)		string
		parg.excludeConditions(1,:)		string
		parg.conditionsOfInterest(1,:)	string = "all"
		parg.includeParameters(1,:)		string
		parg.includeRegressors(1,:)		string
		parg.includeConfounds(1,:)		string
		parg.globalSignal(1,:)			string {mustBeMember(parg.globalSignal, ["global","csf","white_matter","derivative1","power2"])}
		parg.motionParameters(1,:)		string {mustBeMember(parg.motionParameters, ["simple","derivative1","power2"])}
		parg.compcorType(1,1)			string {mustBeMember(parg.compcorType, ["temporal","anatomical"])}
		parg.compcorNum(1,1)				double {mustBeInteger, mustBeNonnegative}
		parg.customizeProtocol
		arg.contrast					= string.empty
		arg.basisFunction				= []
		arg.structure(1,:)				ni.reference.dataset.Map = ni.reference.dataset.Map.empty
		oarg.?ni.glm.fmri.FmriGlmOptions
	end

	parg = namedargs2cell(parg);
	paradigmOptions = ni.glm.fmri.ParadigmOptions(paradigmOptions, parg{:});
	paradigm = ni.glm.fmri.Paradigm([this.protocol], paradigmOptions);
	if ~isempty(arg.basisFunction)
		for i=1:length(paradigm.condition)
			paradigm.condition(i).basisFunction = arg.basisFunction;
		end
	end
	paradigm.contrast = ni.glm.contrast.define(arg.contrast);

	oarg = namedargs2cell(oarg);
	glmOptions = ni.glm.fmri.FmriGlmOptions(glmOptions, oarg{:});
	G = ni.glm.fmri.FmriGlm(paradigm, this, glmOptions);
	G.structure = arg.structure;
end
