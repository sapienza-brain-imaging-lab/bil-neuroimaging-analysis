classdef (HandleCompatible) PebOptions < mixin.serializable
	properties
		model(:,:)					double {mustBeReal, mustBeFinite} = []
		fields(1,:)					string {mustBeMember(fields, ["A","B","C","D","all"])} = "all"
		covarianceComponents(1,1)	string {mustBeMember(covarianceComponents, ["single","fields","all","none"])} = "all"
		greedySearch(1,1)			logical = false
	end

	methods
		function this = PebOptions(arg)
			arguments
				arg.model(:,:)					double {mustBeReal, mustBeFinite}
				arg.fields(1,:)					string {mustBeMember(arg.fields, ["A","B","C","D","all"])} = "all"
				arg.covarianceComponents(1,1)	string {mustBeMember(arg.covarianceComponents, ["single","fields","all","none"])} = "all"
				arg.greedySearch(1,1)			logical = false
			end

			fn = fieldnames(arg);
			for i=1:length(fn)
				this.(fn{i}) = arg.(fn{i});
			end
		end

		function this = set.fields (this, fields)
			if any(fields == "all")
				this.fields = "all";
			else
				this.fields = unique(fields);
			end
		end
	end
end