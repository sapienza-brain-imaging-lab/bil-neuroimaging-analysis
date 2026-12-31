classdef Connection < ni.dcm.internal.DcmSwitchableModelEntity
	properties (GetAccess = public, SetAccess=?io.serializer)
		source(1,1)			ni.dcm.Region
		destination(1,1)	ni.dcm.Region
	end

	methods
		function this = Connection (source, destination)
			arguments
				source(1,:)			ni.dcm.Region = "region"
				destination(1,:)	ni.dcm.Region = "region"
			end

			if isscalar(destination) && isscalar(source)
				this.source = source;
				this.destination = destination;
			else
				if isscalar(destination)
					destination = repmat(destination, size(source));
				elseif isscalar(source)
					source = repmat(source, size(destination));
				elseif length(source) ~= length(destination)
					error('Matrix dimensions must agree.');
				end
				if isempty(source)
					this(:) = [];
					return;
				end
				this.source = source(1);
				this.destination = destination(1);
				this(length(source)) = ni.dcm.Connection(source(end), destination(end));
				for i=2:length(source)-1
					this(i) = ni.dcm.Connection(source(i), destination(i));
				end
			end
		end
	end

	methods (Access = protected)
		function e = compareObjects (this, that)
			e = [this.source] == [that.source] & [this.destination] == [that.destination];
		end

		function str = textRepresentation (this)
			str = toString([this.source]) + " -> " + toString([this.destination]);
		end
	end
end
