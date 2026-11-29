"""--smeared-gen-model forwarding in the local runners, the Condor submitter and the worker."""

import importlib.util
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
PROCESSING = ROOT / 'processing'
sys.path.insert(0, str(ROOT))


class SmearedGenSubmissionTest(unittest.TestCase):
    def test_local_runners(self):
        import pPb8160_runner as runner
        import pp_analyzeMc_cp5tune as pp
        config = runner.RunnerConfig(mc_type=1, is_pb_going_dir=1, trigger_id=0, reco_jet_sel_method=2)
        self.assertEqual(runner.build_command(config, 15)[-3:], ['pPb', '0', '0'])          # default unchanged
        on = runner.RunnerConfig(mc_type=1, is_pb_going_dir=1, trigger_id=0, reco_jet_sel_method=2,
                                 smeared_gen_model='auto')
        self.assertEqual(runner.build_command(on, 15)[-5:], ['pPb', '0', '0', '2', 'auto'])
        self.assertEqual(pp.build_command(Path('x'), Path('i.root'), Path('o.root'), 0, False)[-3:], ['pp', '0', '0'])
        self.assertEqual(pp.build_command(Path('x'), Path('i.root'), Path('o.root'), 0, False, 'auto')[-2:], ['2', 'auto'])
        with self.assertRaises(SystemExit):
            pp.main(['--smeared-gen-model', 'auto', '--jer-smearing-mode', '1', '--dry-run'])

    def test_condor_submit_and_worker(self):
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            inputs = directory / 'inputs_pthat15.list'
            inputs.write_text('/eos/cms/store/input.root\n')
            proxy = directory / 'proxy'
            proxy.write_text('test proxy\n')
            capture = directory / 'argv'
            executable = directory / 'analysis'
            executable.write_text('#!/usr/bin/env bash\nprintf "%s\\n" "$@" > ' + str(capture) + '\nprintf fixture > "$2"\n')
            executable.chmod(0o755)
            repository = directory / 'repository'
            validator = repository / 'processing' / 'validate_job_output.py'
            validator.parent.mkdir(parents=True)
            validator.write_text('from pathlib import Path\nimport sys\n'
                                 'sys.exit(0 if Path(sys.argv[1]).read_bytes() == b"fixture" else 75)\n')
            base = [sys.executable, str(PROCESSING / 'submit_process_forest_condor.py'), str(inputs),
                    str(directory / 'out'), '--mc-type', '1', '--pt-hat', '15', '--proxy', str(proxy),
                    '--executable', str(executable), '--dry-run']
            for model, tail in (('none', ['0', '0', '2']), ('auto', ['0', '2', 'auto'])):
                work = directory / f'work_{model}'
                result = subprocess.run(base + ['--work-dir', str(work), '--smeared-gen-model', model],
                                        capture_output=True, text=True)
                self.assertEqual(result.returncode, 0, result.stderr)
                arguments = next(line for line in next(work.rglob('*.sub')).read_text().splitlines()
                                 if line.startswith('arguments = '))
                self.assertEqual(arguments.split()[-3:], tail, arguments)
                tokens = arguments.removeprefix('arguments = ').split()
                tokens = [str(inputs) if t == '$(input_list)' else
                          str(directory / f'{model}.root') if t == '$(output_file)' else t for t in tokens]
                tokens[0] = str(repository)
                result = subprocess.run([str(PROCESSING / 'run_process_forest_condor.sh'), *tokens],
                                        capture_output=True, text=True)
                self.assertEqual(result.returncode, 0, result.stderr)
                forwarded = capture.read_text().splitlines()
                self.assertEqual(forwarded[-1], 'auto' if model == 'auto' else '2')
            # The model requires hybrid JER smearing and MC input.
            for extra in (['--jer-smearing-mode', '1'], ['--mc-type', '0', '--pd-number', '1', '--trigger-id', '0']):
                result = subprocess.run(base + ['--work-dir', str(directory / 'bad'), '--smeared-gen-model', 'auto', *extra],
                                        capture_output=True, text=True)
                self.assertNotEqual(result.returncode, 0)


if __name__ == '__main__':
    unittest.main()
