/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Utilities for downloading and caching remote reference files (GENCODE) on ftp.ebi.ac.uk
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    resolveReferenceFile() downloads remote references before any process:
      - retries with exponential backoff (default 8 attempts, 30s doubling to 10 min max),
      - resumes partially downloaded files (HTTP Range) instead of starting over,
      - verifies the file (full gzip decompression test, and checks MD5 when the release
        directory publishes an MD5SUMS file)
      - caches verified files in --reference_cache_dir, so later runs reuse them with no
        network access at all
----------------------------------------------------------------------------------------
*/

//
// Return a local, verified copy of a reference file. Downloads (and caches) http(s) URLs.
//
def resolveReferenceFile(location) {
    if (!location) {
        return null
    }
    def location_str = location.toString()
    def lower = location_str.toLowerCase()
    if (!(lower.startsWith('http://') || lower.startsWith('https://'))) {
        return file(location_str)
    }

    def uri = new java.net.URI(location_str)
    def cache_root = params.reference_cache_dir ?: "${workflow.workDir}/reference_cache"
    // Mirror the URL layout under the cache dir: names like GRCh38.primary_assembly.genome.fa.gz
    // repeat across GENCODE releases, so the release directory must be part of the cache path
    def target = file("${cache_root}/${uri.getHost()}${uri.getPath()}")
    def marker = file("${target}.verified")

    // Fast path: a previously verified copy whose size still matches
    if (target.exists() && marker.exists() && marker.text.trim() == target.size().toString()) {
        log.info "Note: using cached reference: ${target}"
        return target
    }

    // A copy without a marker (e.g. placed there by hand): verify it once and keep it if valid
    if (target.exists()) {
        def problem = verifyReferenceFile(target, target.name, fetchExpectedMd5(location_str, target.name))
        if (problem == null) {
            writeVerifiedMarker(target, marker)
            log.info "Using existing reference after verification: ${target}-"
            return target
        }
        log.warn "Existing reference ${target} failed verification (${problem}) so downloading it again."
        target.delete()
    }

    target.parent.mkdirs()
    downloadReferenceWithRetry(location_str, target)
    writeVerifiedMarker(target, marker)
    return target
}

//
// Download url from target with retries, exponential backoff, resume and verification
//
def downloadReferenceWithRetry(url, target) {
    def part = file("${target}.part")
    def max_attempts = Math.max((params.reference_download_attempts ?: 8) as int, 1)
    def base_delay_s = Math.max((params.reference_download_retry_delay ?: 30) as int, 1)
    def max_delay_s = 600
    // Mutable state shared with the retry closure (strict syntax has no while loops)
    def state = [expected_md5: null, last_error: 'unknown error']

    def succeeded = (1..max_attempts).any { attempt ->
        log.info "Downloading reference (attempt ${attempt}/${max_attempts}): ${url}"
        try {
            if (state.expected_md5 == null) {
                state.expected_md5 = fetchExpectedMd5(url, target.name)
            }
            httpDownload(url, part)
            def problem = verifyReferenceFile(part, target.name, state.expected_md5)
            if (problem == null) {
                java.nio.file.Files.move(part, target, java.nio.file.StandardCopyOption.REPLACE_EXISTING)
                log.info "Downloaded and verified ${target.name} (${String.format('%.1f', target.size() / 1048576.0)} MB) -> ${target}"
                return true
            }
            // Corrupt or mismatched data cannot be resumed: start this file over
            part.delete()
            state.last_error = problem
        }
        catch (java.nio.file.NoSuchFileException _e) {
            error("Reference file not found on the server (HTTP 404/410): ${url}\n" +
                "Check that --genome is correct and that the file still exists at that address.")
        }
        catch (Exception e) {
            state.last_error = "${e.getClass().getSimpleName()}: ${e.message}"
        }

        if (attempt < max_attempts) {
            // Exponential backoff capped at max_delay_s
            def delay_s = Math.min(base_delay_s * (1L << Math.min(attempt - 1, 20)), max_delay_s as long)
            log.warn "Download attempt ${attempt}/${max_attempts} failed for ${url} (${state.last_error}). Retrying in ${delay_s}s..."
            Thread.sleep(delay_s * 1000L)
        }
        return false
    }
    if (succeeded) {
        return target
    }
    def last_error = state.last_error

    // Leave any .part file in place so next run resumes from it
    def cache_root = params.reference_cache_dir ?: "${workflow.workDir}/reference_cache"
    error("~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n" +
        "  Could not download reference file after ${max_attempts} attempts:\n" +
        "    ${url}\n" +
        "  Last error: ${last_error}\n" +
        "  \n" +
        "  If this persists, the GENCODE server may be down temporarily, in which case you should attempt to\n" + 
        "  re-run later with -resume. Alternatively, the machine you are running your driver script from\n" + 
        "  (i.e. launching `nextflow run` command) may have no outbound internet access, which can occur on interactive\n" + 
        "  /compute nodes). If this may apply in your case, it is recommended that you download the references\n" + 
        " in advance of running the pipeline and provide them as custom references via the --local_reference_gtf,\n" + 
        " --local_reference_fasta, and (if protein samples included) --S5_custom_protein_fasta parameters.\n" + 
        " See the README for details.\n" +
        "  Note that verified downloads are cached in: ${cache_root}\n" +
        "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~")
}; partial\ndownloads resume), or

//
// One HTTP GET into `part`, resuming from its current size when possible.
// Throws IOException on network errors or truncated transfers (retryable), and NoSuchFileException on 404/410 (not retryable).
//
def httpDownload(url, part) {
    def existing = part.exists() ? part.size() : 0L
    def conn = new java.net.URI(url).toURL().openConnection()
    conn.setConnectTimeout(60000)
    conn.setReadTimeout(300000)
    conn.setRequestProperty('User-Agent', 'sheynkmanlab-lrp2')
    if (existing > 0) {
        conn.setRequestProperty('Range', "bytes=${existing}-")
    }

    def code = conn.getResponseCode()
    if (code == 416 && existing > 0) {
        // Requested range starts at/after the end: the partial file is already complete
        conn.disconnect()
        return
    }
    if (code == 404 || code == 410) {
        conn.disconnect()
        throw new java.nio.file.NoSuchFileException(url)
    }
    if (code != 200 && code != 206) {
        def message = "HTTP ${code} ${conn.getResponseMessage() ?: ''}".trim()
        conn.disconnect()
        throw new java.io.IOException(message)
    }

    // 206 = server honoured the Range request, append; 200 = full content, start over
    def append = (code == 206)
    def expected_bytes = conn.getContentLengthLong()
    // withStream closes both streams even if the transfer fails part-way
    def written = conn.getInputStream().withStream { input ->
        def out = append ?
            java.nio.file.Files.newOutputStream(part, java.nio.file.StandardOpenOption.CREATE, java.nio.file.StandardOpenOption.APPEND) :
            java.nio.file.Files.newOutputStream(part, java.nio.file.StandardOpenOption.CREATE, java.nio.file.StandardOpenOption.TRUNCATE_EXISTING, java.nio.file.StandardOpenOption.WRITE)
        out.withStream { output -> input.transferTo(output) }
    }
    conn.disconnect()
    if (expected_bytes >= 0 && written < expected_bytes) {
        throw new java.io.IOException("transfer interrupted after ${written} of ${expected_bytes} bytes")
    }
}

//
// Returns null if the file is valid, otherwise a short description of the problem.
// .gz files are fully decompressed (catches truncation/corruption). MD5 is checked when known.
//
def verifyReferenceFile(path, name, expected_md5) {
    def digest = java.security.MessageDigest.getInstance('MD5')
    try {
        def raw = new java.security.DigestInputStream(new java.io.BufferedInputStream(java.nio.file.Files.newInputStream(path), 1048576), digest)
        raw.withStream { stream ->
            if (name.endsWith('.gz')) {
                new java.util.zip.GZIPInputStream(stream, 1048576).transferTo(java.io.OutputStream.nullOutputStream())
            }
            // Drain whatever is left so the digest covers the whole file
            stream.transferTo(java.io.OutputStream.nullOutputStream())
        }
    }
    catch (java.io.IOException e) {
        return "integrity check failed: ${e.message}"
    }
    if (expected_md5) {
        def actual = digest.digest().encodeHex().toString()
        if (actual != expected_md5) {
            return "MD5 mismatch (expected ${expected_md5}, got ${actual})"
        }
    }
    return null
}

//
// Best effort: GENCODE-style release directories publish an MD5SUMS file. 
// Returns: null if unavailable.
//
def fetchExpectedMd5(url, name) {
    try {
        def md5_url = url.substring(0, url.lastIndexOf('/')) + '/MD5SUMS'
        def conn = new java.net.URI(md5_url).toURL().openConnection()
        conn.setConnectTimeout(30000)
        conn.setReadTimeout(60000)
        conn.setRequestProperty('User-Agent', 'sheynkmanlab-lrp2')
        if (conn.getResponseCode() != 200) {
            return null
        }
        def match = conn.getInputStream().getText('UTF-8').readLines()
            .collect { line -> line.trim().split(/\s+/) }
            .find { fields -> fields.size() == 2 && fields[1].replaceFirst(/^\*/, '') == name }
        return match ? match[0].toLowerCase() : null
    }
    catch (Exception _e) {
        return null
    }
}

def writeVerifiedMarker(target, marker) {
    try {
        marker.text = target.size().toString()
    }
    catch (Exception e) {
        // Read-only cache (e.g. a shared, pre-populated directory): the file is still usable
        log.debug "Could not write ${marker}: ${e.message}"
    }
}
