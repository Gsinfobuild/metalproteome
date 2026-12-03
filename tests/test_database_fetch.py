from email.message import Message
from io import BytesIO
import json
from urllib.error import HTTPError
from urllib.parse import parse_qs, urlsplit

from metalproteome import database_details, public_data, reference
from metalproteome.core import Annotation


def test_reference_snapshot_reuses_only_current_valid_cache(tmp_path, monkeypatch):
    cache = tmp_path / "cache"
    monkeypatch.setenv("METALPROTEOME_CACHE_DIR", str(cache))
    organism = reference.organism_for("UP000000757")
    fasta = b">DEMO\nMADCGH\n"
    entry = {"primaryAccession": "DEMO"}
    release = "fixture_01"
    calls = []

    def download(url, *, destination=None):
        headers = {"X-UniProt-Release": release, "X-Total-Results": "2"}
        params = parse_qs(urlsplit(url).query)
        if destination is not None:
            calls.append("FASTA")
            destination.write_bytes(fasta)
            return b"", headers
        if params.get("size") == ["1"]:
            calls.append("probe")
            return b"{}", headers
        if "cursor" not in params:
            calls.append("page 1")
            headers["Link"] = '<https://rest.uniprot.org/uniprotkb/search?cursor=next>; rel="next"'
        else:
            calls.append("page 2")
        return json.dumps({"results": [entry]}).encode(), headers

    monkeypatch.setattr(reference, "reference_request", download)
    cold = reference.fetch_snapshot(organism, tmp_path)
    assert calls == ["probe", "FASTA", "page 1", "page 2"]
    assert not cold.cache_hit
    calls.clear()
    warm = reference.fetch_snapshot(organism, tmp_path)
    assert calls == ["probe"]
    assert warm.cache_hit and warm.fasta.read_bytes() == fasta
    assert warm.entries == [entry, entry] and warm.evidence_sha256 == cold.evidence_sha256

    next((cache / "uniprot").glob("*.zip")).write_bytes(b"damaged archive")
    calls.clear()
    assert not reference.fetch_snapshot(organism, tmp_path).cache_hit
    assert calls == ["probe", "FASTA", "page 1", "page 2"]
    release = "fixture_02"
    calls.clear()
    snapshot = reference.fetch_snapshot(organism, tmp_path)
    assert snapshot.release == release and not snapshot.cache_hit
    assert calls == ["probe", "FASTA", "page 1", "page 2"]


def test_public_transport_retries_429_with_retry_after(monkeypatch):
    url = "https://rest.uniprot.org/uniprotkb/search"
    headers = Message()
    headers["Retry-After"] = "0"
    delays = []

    class Response(BytesIO):
        headers = {}

        def geturl(self):
            return url

    def open_response(request, *, timeout):
        assert request.full_url == url
        if not delays:
            raise HTTPError(url, 429, "Rate limited", headers, None)
        return Response(b"success")

    monkeypatch.setattr(public_data, "urlopen", open_response)
    monkeypatch.setattr(public_data, "sleep", delays.append)
    assert public_data.fetch_public(url) == (b"success", {})
    assert delays == [0]


def test_public_metadata_batches_ids_caches_and_survives_optional_failure(tmp_path, monkeypatch):
    monkeypatch.setenv("METALPROTEOME_CACHE_DIR", str(tmp_path))
    calls = []
    fail_pdbe = False

    def download(url, *, data=None, **kwargs):
        calls.append(url)
        if url == database_details.INTERPRO_URL:
            return (b"ENTRY_AC\tENTRY_TYPE\tENTRY_NAME\nIPR000001\tDomain\tExample\nIPR000002\tFamily\tOther\n",
                    {"Last-Modified": "fixture"})
        if url == database_details.QUICKGO_URL + "GO:0005509,GO:0008270":
            return json.dumps({"results": [{"id": "GO:0005509", "name": "Example term"}]}).encode(), {}
        assert url == database_details.PDBE_URL and data == b"1xyz"
        if fail_pdbe:
            raise OSError("Service unavailable")
        return b'{"1xyz":[{"title":"Example structure","release_date":"20260618"}]}', {}

    monkeypatch.setattr(database_details, "fetch_public", download)
    annotations = [Annotation("fixture private name", "private function", "GO:0005509;invalid;GO:0008270", "", "fixture",
                              interpro_ids="IPR000001;IPR000001", pdb_ids="1XYZ")]
    first_rows, states = database_details.metadata_for_annotations(annotations)
    assert [row["identifier"] for row in first_rows] == ["IPR000001", "GO:0005509", "1XYZ"]
    assert [state["status"] for state in states] == ["complete", "partial", "complete"]
    assert len(calls) == 3 and not any(state["cache_hit"] for state in states)
    calls.clear()
    rows, states = database_details.metadata_for_annotations(annotations)
    assert rows == first_rows and not calls and all(state["cache_hit"] for state in states)

    fail_pdbe = True
    next((tmp_path / "metadata-v1" / "PDBe").glob("*.json")).write_text("corrupt", encoding="utf-8")
    rows, states = database_details.metadata_for_annotations(annotations)
    assert rows == first_rows[:2] and calls == [database_details.PDBE_URL]
    assert states[-1] == {"database": "PDBe", "status": "unavailable", "requested": 1, "retrieved": 0}
