classdef Modulation < ni.dcm.internal.DcmSwitchableModelEntity
	properties (GetAccess = public, SetAccess=?io.serializer)
		source
		connection(1,:)		ni.dcm.Connection
	end

	methods
		function this = Modulation (source, connection)
			arguments
				source(1,:)			{mustBeA(source, ["char","cell","string","ni.dcm.Condition","ni.dcm.Region"])} = "condition"
				connection(1,:)		ni.dcm.Connection = ni.dcm.Connection("region", "region")
			end

			if ischar(source) || iscell(source) || isstring(source)
				source = ni.dcm.Condition(string(source));
			end
			if isscalar(connection) && isscalar(source)
				this.source = source;
				this.connection = connection;
			else
				if isscalar(connection)
					connection = repmat(connection, size(source));
				elseif isscalar(source)
					source = repmat(source, size(connection));
				elseif length(source) ~= length(connection)
					error('Matrix dimensions must agree.');
				end
				this.source = source(1);
				this.connection = connection(1);
				this(length(source)) = ni.dcm.Modulation(source(end), connection(end));
				for i=2:length(source)-1
					this(i) = ni.dcm.Modulation(source(i), connection(i));
				end
			end
		end
	end

	methods (Access = protected)
		function e = compareObjects (this, that)
			e = cellfun(@eq, {this.source}, {that.source}) & [this.connection] == [that.connection];
		end

		function str = textRepresentation (this)
			src = arrayfun(@toString, [this.source]);
			str = src + " -> (" + toString([this.connection]) + ")";
		end
	end

	properties (Access = private, Constant)
		customizeEncoding = @customizeEncoding
	end
end

function customizeEncoding (serializationInfo)
	serializationInfo.AfterDecoding = @afterDecoding;
	serializationInfo.Property("source").Enabled = false;
	addProperty(serializationInfo, "condition", ...
		Encoder=@encodeCondition, SerializationMode="node", Optional=true);
	addProperty(serializationInfo, "region", ...
		Encoder=@encodeRegion, SerializationMode="node", Optional=true);
	serializationInfo.Property("connection").Encoder = @encodeConnection;
	serializationInfo.AfterDecoding = @afterDecoding;
end

function value = encodeCondition (obj, ~, ~)
	if isa(obj.source, 'ni.dcm.Condition')
		value = obj.source;
	else
		value = missing;
	end
end

function value = encodeRegion (obj, ~, ~)
	if isa(obj.source, 'ni.dcm.Region')
		value = obj.source;
	else
		value = missing;
	end
end

function value = encodeConnection (~, value, ~)
	value = struct('source', value.source, 'destination', value.destination);
end

function this = afterDecoding (this, object)
	if isfield(object.Properties, 'condition')
		this.source = ni.dcm.Condition(object.Properties.condition);
	else
		this.source = ni.dcm.Region(object.Properties.region);
	end
end
