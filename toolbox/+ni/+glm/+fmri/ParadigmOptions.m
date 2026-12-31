classdef (Sealed) ParadigmOptions < mixin.serializable & mixin.comparable
	properties (Access = public)
		trialTypeColumn(1,:)		string {mustBeNonzeroLengthText} = string.empty
		includeConditions(1,:)		string = string.empty
		excludeConditions(1,:)		string = string.empty
		conditionsOfInterest(1,:)	string = "all"
		includeParameters(1,:)		string = string.empty
		orthogonalizeParameters(1,1)	logical = true
		meanCenterParameters(1,1)	logical = true
		includeRegressors(1,:)		string = string.empty
		includeConfounds(1,:)		string = string.empty
		globalSignal(1,:)			string {mustBeMember(globalSignal, ["global","csf","white_matter","derivative1","power2"])} = []
		motionParameters(1,:)		string {mustBeMember(motionParameters, ["simple","derivative1","power2"])} = []
		compcorType(1,1)			string {mustBeMember(compcorType, ["temporal","anatomical"])} = "anatomical"
		compcorNum(1,1)				double {mustBeInteger, mustBeNonnegative} = 0
		customizeProtocol			{mustBeFunction} = []
	end
	
	methods
		function this = ParadigmOptions (options, arg)
			arguments
				options			ni.glm.fmri.ParadigmOptions {mustBeScalarOrEmpty} = ni.glm.fmri.ParadigmOptions.empty
				arg.?ni.glm.fmri.ParadigmOptions
			end
			
			if ~isempty(options)
				this = options;
			end
			fn = fieldnames(arg);
			for i=1:length(fn)
				this.(fn{i}) = arg.(fn{i});
			end
		end
		
		function this = set.customizeProtocol (this, fcn)
			this.customizeProtocol = mustBeFunction(fcn);
		end
	end
	
	methods (Access = protected)
		function e = compareObjects (this, that)
			e = compareObjects@mixin.comparable(this, that);
			cp1 = cellfun(@convertFunctionHandle, {this(e).customizeProtocol}, 'UniformOutput', false);
			cp2 = cellfun(@convertFunctionHandle, {that(e).customizeProtocol}, 'UniformOutput', false);
			e(e) = cellfun(@isequal, cp1, cp2);
		end

		function p = getComparableProperties (this)
			p = getComparableProperties@mixin.comparable(this);
			p(strcmp(p, 'customizeProtocol')) = [];
		end
	end
end

function val = mustBeFunction (val)
	if isempty(val)
		val = [];
	elseif ~isa(val, 'function_handle')
		val = mustBeValidString(val);
		val = str2func(val);
	end
end

function val = mustBeValidString (val)
	arguments
		val(1,1)	string {mustBeNonzeroLengthText}
	end
end

function val = convertFunctionHandle (val)
	if ~isempty(val)
		val = func2str(val);
	end
end