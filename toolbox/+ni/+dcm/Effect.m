classdef Effect < ni.dcm.internal.DcmSwitchableModelEntity
	properties (GetAccess = public, SetAccess=?io.serializer)
		condition(1,:)		ni.dcm.Condition
		region(1,:)			ni.dcm.Region
	end

	methods
		function this = Effect (condition, region)
			arguments
				condition(1,:)	ni.dcm.Condition = "condition"
				region(1,:)		ni.dcm.Region = "region"
			end

			if isscalar(region) && isscalar(condition)
				this.condition = condition;
				this.region = region;
			else
				if isscalar(region)
					region = repmat(region, size(condition));
				elseif isscalar(condition)
					condition = repmat(condition, size(region));
				elseif length(condition) ~= length(region)
					error('Matrix dimensions must agree.');
				end
				this.condition = condition(1);
				this.region = region(1);
				this(length(condition)) = ni.dcm.Effect(condition(end), region(end));
				for i=2:length(condition)-1
					this(i) = ni.dcm.Effect(condition(i), region(i));
				end
			end
		end
	end
	
	methods (Access = protected)
		function e = compareObjects (this, that)
			e = [this.condition] == [that.condition] & [this.region] == [that.region];
		end

		function str = textRepresentation (this)
			str = toString([this.condition]) + " -> " + toString([this.region]);
		end
	end
end