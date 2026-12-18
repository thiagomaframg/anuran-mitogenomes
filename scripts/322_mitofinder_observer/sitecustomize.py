# Python 2 compatible read-only observation of MiTFi subprocess lifecycle.
import subprocess, os, time, json
_Original = subprocess.Popen
class ObservedPopen(_Original):
    def __init__(self, *args, **kwargs):
        command = args[0] if args else kwargs.get('args', [])
        self._mitfi = 'mitfi.jar' in str(command)
        self._started = time.time()
        self._reported = False
        self._command = command
        self._cwd = kwargs.get('cwd', os.getcwd())
        _Original.__init__(self, *args, **kwargs)
        if self._mitfi:
            self._log('started')
    def _log(self, state):
        path = os.environ.get('MITFI_OBSERVER_LOG')
        if path:
            with open(path, 'a') as f:
                f.write(json.dumps(dict(state=state, command=self._command, cwd=self._cwd, pid=self.pid, exit_code=self.returncode, runtime_seconds=time.time()-self._started))+'\n')
    def wait(self, *args, **kwargs):
        result = _Original.wait(self, *args, **kwargs)
        if self._mitfi and not self._reported:
            self._log('completed')
            self._reported = True
        return result
subprocess.Popen = ObservedPopen
