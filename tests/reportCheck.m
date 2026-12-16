function reportCheck(name, ok, msg)
%REPORTCHECK  Print one pass/fail line for the test scripts.
if ok, tag = ' ok '; else, tag = 'FAIL'; end
fprintf('[%s] %s\n       %s\n', tag, name, msg);
end
