classdef (Abstract) DcmModelEntity < mixin.comparable & mixin.serializable & matlab.mixin.CustomDisplay & matlab.mixin.CustomCompactDisplayProvider
	methods (Access = protected)
		function header = getHeader (this)
			if isscalar(this)
				header = sprintf('  %s %s\n\n', ...
					matlab.mixin.CustomDisplay.getClassNameForHeader(this), ...
					toString(this));
			elseif isempty(this)
				header = sprintf('  %s %s array\n\n', ...
					matlab.mixin.CustomDisplay.convertDimensionsToString(this), ...
					matlab.mixin.CustomDisplay.getClassNameForHeader(this));
			else
				header = sprintf('  %s %s array: %s\n\n', ...
					matlab.mixin.CustomDisplay.convertDimensionsToString(this), ...
					matlab.mixin.CustomDisplay.getClassNameForHeader(this), ...
					join(toString(this), ", "));
			end
		end

		function groups = getPropertyGroups (~)
			groups = [];
		end
	end

	methods (Access = public)
		function str = toString (this)
			arguments
				this(1,:)
			end

			str = strings(size(this));
			for i=1:length(this)
				str(i) = textRepresentation(this(i));
			end
		end

		function displayRep = compactRepresentationForSingleLine(this, displayConfig, width)
			displayRep = widthConstrainedDataRepresentation(this, displayConfig, width,...
				StringArray=toString(this), AllowTruncatedDisplayForScalar=true);
		end

		function displayRep = compactRepresentationForColumn(this, displayConfig, ~)
			str = num2cell(reshape(textRepresentation(this), size(this,1), []), 2);
			str = cellfun(@(x)join(x, ", "), str);

			import matlab.display.DimensionsAndClassNameRepresentation;
			displayRep = DimensionsAndClassNameRepresentation(this,...
				displayConfig, Annotation=str);
		end
	end

	methods (Access = protected, Abstract)
		str = textRepresentation (this);
	end
end