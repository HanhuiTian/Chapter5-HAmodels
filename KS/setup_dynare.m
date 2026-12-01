function folder=setup_dynare
% 优先使用调用者已加入路径的 Dynare 7.1。
if isempty(which('dynare'))
    folder='C:/Program Files/dynare/7.1/matlab';
    assert(isfolder(folder),'请先 addpath 到本机 Dynare 7.1 的 matlab 文件夹。');
    addpath(folder);
end
folder=fileparts(which('dynare'));
assert(startsWith(dynare_version,'7.1'),'本教学包使用 Dynare 7.1。');
end
