classdef (Abstract) DcmSwitchableModelEntity < ni.dcm.internal.DcmModelEntity
	properties (GetAccess = public, SetAccess=?io.serializer)
		isSwitchable = false
	end

	methods
		function this = switchable (this)
			if ~isempty(this)
				[this.isSwitchable] = deal(true);
			end
		end

		function str = toString (this)
			flag = strings(size(this));
			flag([this.isSwitchable]) = "?";
			str = toString@ni.dcm.internal.DcmModelEntity(this) + flag;
		end
	end

	properties (Access = private, Constant)
		customizeEncoding = @customizeEncoding
	end
end

function customizeEncoding (serializationInfo)
	prop = serializationInfo.Property("isSwitchable");
	prop.SerializedName = "switchable";
	prop.SerializationMode = "attribute";
	prop.Optional = true;
end
