function out = set_options( default, in )
%SETOPTIONS utility function for setting default optional parameters
    if (nargin == 1) || isempty(in)
        user_fields = [];
    else
        if isstruct(in)
            user_fields = fieldnames(in);
        else
            user_fields = in(1:2:end);
            in = struct(in{:});
        end
    end
    if isstruct(default)
        out = default;
    else
        out = struct(default{:});
    end
    for k = 1:length(user_fields)
        out.(user_fields{k}) = in.(user_fields{k});
    end
end