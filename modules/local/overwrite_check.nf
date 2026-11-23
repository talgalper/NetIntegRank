// modules/local/overwrite_check.nf
//
// Launch-time checks, run by main.nf before any process starts (see "Overwrite check" in the README).
//
// A run is stopped, with a command that avoids the problem, when it would overwrite an earlier run's results:
//   1. --outdir already holds results (hhnet/, hhnet_processing/ or ranking/). Exception: a -resume of the run
//      that wrote them, from the same input data (pipeline_info/run_record.tsv records the session and data).
//   2. The HHNet run folder (<hhnet_dir>/runs/<hhnet_run_id>/, or <hhnet_dir>/ itself without a run ID) holds a
//      run made from other input data, or one that did not record its data (data/run_inputs.tsv, written by
//      bin/run_hhnet.sh). A rerun of the same data in the same folder is safe and is not stopped.
// --overwrite true skips both checks.

// --scores must name exactly one file: given several, the pipeline would run only one of them
def singleScoresFile(scores) {
  def found = files(scores, checkIfExists: true)
  if( found.size() != 1 ) {
    error("--scores matched ${found.size()} files (${found.collect { f -> f.name }.sort().join(', ')}). NetIntegRank takes one score file per run: run it once for each file, with its own --hhnet_run_id and --outdir.")
  }
  return found[0]
}

def fileSha256(path) {
  def md = java.security.MessageDigest.getInstance('SHA-256')
  path.withInputStream { stream -> stream.eachByte(1048576) { buf, n -> md.update(buf, 0, n) } }
  return md.digest().encodeHex().toString()
}

// The HHNet folder run_hhnet.sh uses: --hhnet_dir (relative paths are inside bin/), else
// bin/hierarchical_hotnet if it exists, else bin/hierarchical-hotnet
def hhnetHome(projectDir, hhnetDir) {
  if( hhnetDir ) {
    def p = hhnetDir.toString()
    return p.startsWith('/') ? file(p) : file("${projectDir}/bin/${p}")
  }
  def underscore = file("${projectDir}/bin/hierarchical_hotnet")
  return underscore.resolve('src').exists() ? underscore : file("${projectDir}/bin/hierarchical-hotnet")
}

// run_hhnet.sh replaces characters other than A-Z a-z 0-9 . _ - in the run ID with _
def safeRunId(runId) {
  return runId ? runId.toString().replaceAll('[^A-Za-z0-9._-]', '_') : null
}

def hhnetRunFolder(home, runId) {
  return runId ? home.resolve('runs').resolve(safeRunId(runId)) : home
}

// key<TAB>value lines into a map, or null when the file does not exist
def readRecord(path) {
  if( !path.exists() ) {
    return null
  }
  def rec = [:]
  path.readLines().findAll { line -> line.contains('\t') }.each { line ->
    def parts = line.split('\t', 2)
    rec[parts[0]] = parts[1]
  }
  return rec
}

// null when the HHNet run folder can take this run, else why not
def runFolderConflict(folder, inputs) {
  def used = ['data', 'intermediate', 'results'].any { d -> folder.resolve(d).exists() }
  if( !used ) {
    return null
  }
  def rec = readRecord(folder.resolve('data/run_inputs.tsv'))
  if( rec == null ) {
    return "holds an earlier HHNet run that did not record which data it was made from (an earlier version of NetIntegRank, or a run that stopped early)"
  }
  def diffs = []
  if( rec.scores_sha256 != inputs.scores_sha256 ) {
    diffs.add("scores ${rec.scores}")
  }
  if( rec.ppi_sha256 != inputs.ppi_sha256 ) {
    diffs.add("PPI ${rec.ppi}")
  }
  return diffs ? "holds an HHNet run made from other input data (${diffs.join('; ')})" : null
}

// null when --outdir can take this run, else why not
def outdirConflict(outdir, inputs, resume, sessionId) {
  def found = ['hhnet', 'hhnet_processing', 'ranking'].findAll { d -> outdir.resolve(d).exists() }
  if( !found ) {
    return null
  }
  def rec = readRecord(outdir.resolve('pipeline_info/run_record.tsv'))
  def sameData = rec != null && rec.scores_sha256 == inputs.scores_sha256 && rec.ppi_sha256 == inputs.ppi_sha256
  if( resume && sameData && rec.session_id == sessionId?.toString() ) {
    return null
  }
  def where = found.collect { d -> "${d}/" }.join(', ')
  def from = rec ? " (run ${rec.run_name}, started ${rec.started}, from scores ${rec.scores})" : ""
  def note = resume ? ". -resume may write into an output folder only from the run it resumes, with the same input data" : ""
  return "already holds results: ${where}${from}${note}"
}

def shellQuote(value) {
  def s = value.toString()
  return s.matches('[A-Za-z0-9._/:=@%+-]+') ? s : "'" + s.replace("'", "'\\''") + "'"
}

// The command line with the given --flag values set (an existing --flag value / --flag=value is replaced)
def commandWith(commandLine, changes) {
  def cmd = ' ' + commandLine.toString().trim()
  changes.each { flag, _value ->
    cmd = cmd.replaceAll("\\s--${flag}(?:=|\\s+)(?:'[^']*'|\"[^\"]*\"|[^\\s'\"-]\\S*)", '')
  }
  def added = changes.collect { flag, value -> " --${flag} ${shellQuote(value)}" }.join('')
  return cmd.trim() + added
}

// The first of name, name_2, name_3, ... for which ok(name) is true
def firstFree(names, ok) {
  return names.find { n -> ok.call(n) }
}

def checkOverwrite(opts) {
  def inputs = [scores: opts.scores, scores_sha256: fileSha256(opts.scores),
                ppi: opts.ppi, ppi_sha256: fileSha256(opts.ppi)]
  def home = hhnetHome(opts.projectDir, opts.hhnetDir)
  def folder = hhnetRunFolder(home, opts.runId)
  def outdir = file(opts.outdir.toString())

  if( opts.overwrite ) {
    return inputs
  }

  def folderWhy = runFolderConflict(folder, inputs)
  def outdirWhy = outdirConflict(outdir, inputs, opts.resume, opts.sessionId)
  if( folderWhy == null && outdirWhy == null ) {
    return inputs
  }

  // Suggested names come from the score file's name: scores/A.csv -> run ID A, output folder results_A
  def base = opts.scores.name.tokenize('.')[0].replaceAll('[^A-Za-z0-9._-]', '_')
  def changes = [:]
  if( folderWhy != null || !opts.runId ) {
    def ids = [base] + (2..99).collect { i -> "${base}_${i}".toString() }
    changes.hhnet_run_id = firstFree(ids) { id ->
      id != safeRunId(opts.runId) && runFolderConflict(hhnetRunFolder(home, id), inputs) == null
    } ?: "${base}_${opts.sessionId.toString().take(8)}".toString()
  }
  if( outdirWhy != null ) {
    def stem = opts.outdir.toString().replaceAll('/+$', '')
    def last = stem.tokenize('/') ? stem.tokenize('/').last() : stem
    def first = (last == base || last.endsWith("_${base}")) ? stem : "${stem}_${base}".toString()
    def dirs = (first == stem ? [] : [first]) + (2..99).collect { i -> "${first}_${i}".toString() }
    changes.outdir = firstFree(dirs) { d -> outdirConflict(file(d), inputs, false, null) == null } ?:
      "${stem}_${opts.sessionId.toString().take(8)}".toString()
  }

  def folderName = opts.runId ? "HHNet run folder ${folder}" : "HHNet folder ${folder} (used by every run without --hhnet_run_id)"
  def lines = ['This run would overwrite the results of an earlier run, so it stopped before running anything.', '']
  if( outdirWhy != null ) {
    lines.add("  * --outdir ${opts.outdir} ${outdirWhy}.")
  }
  if( folderWhy != null ) {
    lines.add("  * ${folderName} ${folderWhy}.")
  }
  def what = changes.size() == 2 ? 'run ID and output folder' : (changes.outdir ? 'output folder' : 'run ID')
  lines.addAll(['', "To keep the earlier results, give this run its own ${what}:", '',
                "    ${commandWith(opts.commandLine, changes)}".toString()])
  if( folderWhy == null && !opts.runId ) {
    lines.add("  (A run ID is suggested because without one every run shares the HHNet folder ${folder}.)".toString())
  }
  lines.addAll(['', 'To replace them, add --overwrite true. Files with the same names are replaced; files this run', 'does not make are left where they are:', '',
                "    ${commandWith(opts.commandLine, [overwrite: 'true'])}".toString(), ''])
  error(lines.join('\n'))
}

// Written into --outdir once the checks pass, so a later run can tell who wrote the results there
def writeRunRecord(outdirPath, inputs, wf) {
  def dir = file(outdirPath.toString()).resolve('pipeline_info')
  dir.mkdirs()
  dir.resolve('run_record.tsv').text = [
    "session_id\t${wf.sessionId}",
    "run_name\t${wf.runName}",
    "started\t${wf.start.format(java.time.format.DateTimeFormatter.ofPattern('yyyy-MM-dd HH:mm:ss'))}",
    "scores\t${inputs.scores}",
    "scores_sha256\t${inputs.scores_sha256}",
    "ppi\t${inputs.ppi}",
    "ppi_sha256\t${inputs.ppi_sha256}",
    "command\t${wf.commandLine}"
  ].join('\n') + '\n'
}
