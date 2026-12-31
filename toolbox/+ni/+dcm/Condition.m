classdef Condition < ni.dcm.internal.DcmModelEntity
	properties (GetAccess = public, SetAccess=?io.serializer)
		name
		originalName
	end

	methods
		function this = Condition (name, originalName)
			arguments
				name(1,:)			string {mustBeNonzeroLengthText} = "condition"
				originalName(1,:)	string {mustBeNonzeroLengthText} = string.empty
			end

			if isempty(name)
				this(:) = [];
			else
				if isempty(originalName)
					originalName = name;
				else
					assert(length(name) == length(originalName), 'Matrix dimensions must agree.');
				end
				this = repmat(this, size(name));
				for i=1:length(name)
					this(i).name = name(i);
					this(i).originalName = originalName(i);
				end
			end
		end
	end

	methods (Access = protected)
		function e = compareObjects (this, that)
			e = [this.name] == [that.name];
		end

		function str = textRepresentation (this)
			str = [this.name];
		end

		function encodeObject (this, encoder)
			setValue(encoder, this.name);
		end

		function this = decodeObject (this, decoder)
			this.name = getValue(decoder, "string");
		end
	end

	properties (Access = private, Constant)
		customizeEncoding = @customizeEncoding
	end
end

function customizeEncoding (serializationInfo)
	serializationInfo.RootName = "DcmCondition";
	[serializationInfo.PropertyList.Enabled] = deal(false);
end
