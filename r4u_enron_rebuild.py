#!/usr/bin/env python3
"""Explicit NEW Enron reconstruction: streaming RFC-mail CSV to weekly edges.

This is not the undocumented historical tensor. The input must be the raw
Kaggle-style file,message CSV. Only hashed addresses, message digests, dates,
and aggregated communication counts are retained. Uses Python stdlib only.
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
from datetime import date, datetime, timezone
from email import policy
from email.parser import HeaderParser
from email.utils import getaddresses, parsedate_to_datetime
import hashlib
import json
from pathlib import Path
import re
import sqlite3
import sys
import tempfile

NODES = 200
WEEKS = 196
BATCH = 16000
SCHEMA = "r4u_enron_weekly_v1"
LFS_PREFIX = b"version https://git-lfs.github.com/spec/v1"
HEADER_END = re.compile(r"\r?\n\r?\n")
ADDR = re.compile(r"^[^\s<>@,;:]+@[^\s<>@,;:]+$")
PARSER = HeaderParser(policy=policy.compat32)


def digest(data: bytes) -> bytes:
    return hashlib.sha256(data).digest()


def addresses(values: list[str]) -> set[bytes]:
    """Lower-case complete address, not display name; no plaintext output."""
    strings = [str(x) for x in values]
    # Python 3.13 introduced stricter getaddresses; retain tolerant RFC
    # parsing of old mail headers across versions, then validate addresses.
    try:
        parsed = getaddresses(strings, strict=False)
    except TypeError:
        parsed = getaddresses(strings)
    result = set()
    for _, address in parsed:
        address = address.strip().lower()
        if ADDR.fullmatch(address) and not any(ord(c) < 32 for c in address):
            result.add(digest(address.encode("utf-8")))
    return result


def monday_ordinal(value: date) -> int:
    return value.toordinal() - value.weekday()


def parse_message(message: str, stats: Counter) -> tuple[int, bytes, set[bytes], bytes] | None:
    # Parse headers only (not attached message bodies). Preserve raw body
    # only transiently for a digest when Message-ID is missing.
    match = HEADER_END.search(message)
    header = message[:match.start()] if match else message
    try:
        h = PARSER.parsestr(header, headersonly=True)
    except (ValueError, TypeError):
        stats["malformed_headers"] += 1
        return None
    try:
        dt = parsedate_to_datetime(str(h.get("Date", "")))
        if dt.tzinfo is None:
            dt = dt.replace(tzinfo=timezone.utc)
            stats["naive_date_assumed_utc"] += 1
        else:
            dt = dt.astimezone(timezone.utc)
        week = monday_ordinal(dt.date())
    except (ValueError, TypeError, OverflowError, AttributeError):
        stats["invalid_or_missing_date"] += 1
        return None
    try:
        senders = addresses(h.get_all("From", []))
        if len(senders) != 1:
            stats["ambiguous_or_missing_sender"] += 1
            return None
        sender = next(iter(senders))
        recipients = addresses(h.get_all("To", []) + h.get_all("Cc", []))
        recipients.discard(sender)
        if not recipients:
            stats["no_nonself_to_cc_recipient"] += 1
            return None
    except (ValueError, TypeError, UnicodeError):
        stats["malformed_addresses"] += 1
        return None
    message_id = str(h.get("Message-ID", "")).strip().strip("<>").strip().lower()
    if message_id:
        key = digest(b"id\0" + message_id.encode("utf-8"))
        stats["eligible_rows_with_message_id"] += 1
    else:
        # Exact complete-message digest (normalizing CRLF to LF only) is a
        # fallback, not a guarantee of deduplication of altered copies.
        key = digest(b"message\0" + message.replace("\r\n", "\n").encode("utf-8"))
        stats["eligible_rows_without_message_id"] += 1
    return week, sender, recipients, key


def choose_start(counts: Counter, explicit: str) -> int:
    if explicit:
        day = date.fromisoformat(explicit)
        if day.weekday() != 0:
            raise ValueError("window_start must be an ISO date that is a Monday (UTC).")
        return day.toordinal()
    if not counts:
        raise ValueError("No eligible dated messages were found.")
    first, last = min(counts), max(counts)
    # If span is shorter than WEEKS, pad trailing weeks with zeros.
    latest_start = max(first, last - 7 * (WEEKS - 1))
    score = sum(counts.get(first + 7*i, 0) for i in range(WEEKS))
    best_score, best = score, first
    for start in range(first+7, latest_start+1, 7):
        score -= counts.get(start-7, 0)
        score += counts.get(start+7*(WEEKS-1), 0)
        if score > best_score:  # equal scores retain earliest window
            best_score, best = score, start
    return best


def raw_identity(path: Path) -> tuple[str, int, int]:
    st = path.stat()
    sha = hashlib.sha256()
    with path.open("rb") as fh:
        head = fh.read(128)
        if head.startswith(LFS_PREFIX):
            raise ValueError("emails.csv is a Git LFS pointer, not real CSV bytes. Retrieve the actual LFS object first.")
        sha.update(head)
        while block := fh.read(8 * 1024**2):
            sha.update(block)
    return sha.hexdigest(), st.st_size, st.st_mtime_ns


def rebuild(source: Path, triplets: Path, metadata_path: Path, window_start: str="") -> dict:
    if not source.is_file():
        raise FileNotFoundError("Actual emails.csv does not exist.")
    if triplets.exists() or metadata_path.exists():
        raise FileExistsError("Refuse to overwrite output triplets/metadata.")
    for p in (triplets, metadata_path):
        p.parent.mkdir(parents=True, exist_ok=True)
    if window_start:
        # Validate the explicit window before scanning the large source.
        choose_start(Counter(), window_start)
    print("Verifying raw CSV SHA256 (one sequential read)...", flush=True)
    source_sha, source_bytes, source_mtime = raw_identity(source)
    limit = sys.maxsize
    while True:
        try:
            csv.field_size_limit(limit)
            break
        except OverflowError:
            limit //= 10
    # SQLite stores only SHA256-address keys + integer weekly counts.
    # The temporary database and message digests are not delivered.
    with tempfile.TemporaryDirectory(prefix="r4u_enron_", dir=str(triplets.parent)) as scratch:
        db = sqlite3.connect(str(Path(scratch) / "weekly_edges.sqlite"))
        try:
            db.execute("PRAGMA journal_mode=OFF")
            # Intermediate index is private and disposable; transaction
            # durability isn't required until publishing final outputs.
            db.execute("PRAGMA synchronous=OFF")
            db.execute("CREATE TABLE edges (wk INTEGER NOT NULL, sender BLOB NOT NULL, receiver BLOB NOT NULL, n INTEGER NOT NULL, PRIMARY KEY(wk,sender,receiver)) WITHOUT ROWID")
            sql = "INSERT INTO edges VALUES (?,?,?,1) ON CONFLICT(wk,sender,receiver) DO UPDATE SET n=n+1"
            stats: Counter = Counter()
            weeks: Counter = Counter()
            seen: set[bytes] = set()
            pending: list[tuple[int,bytes,bytes]] = []
            with source.open("rt", encoding="utf-8-sig", errors="replace", newline="") as f:
                reader = csv.reader(f, strict=True)
                header = next(reader, None)
                if header is None or len(header)!=2:
                    raise ValueError("Unknown CSV schema: expected exactly file,message columns.")
                fields = [x.strip().lower() for x in header]
                if set(fields)!={"file", "message"}:
                    raise ValueError("Unknown CSV schema: expected exactly file,message columns; no data guessed.")
                midx=fields.index("message")
                for row in reader:
                    stats["csv_rows"] += 1
                    if len(row)!=2:
                        raise ValueError(f"Malformed CSV record at data row {stats['csv_rows']}: expected two columns.")
                    parsed = parse_message(row[midx], stats)
                    if parsed is not None:
                        wk, sender, recipients, key = parsed
                        if key in seen:
                            stats["duplicate_eligible_rows"] += 1
                        else:
                            seen.add(key)
                            weeks[wk]+=1
                            stats["unique_eligible_messages"]+=1
                            stats["unique_eligible_directed_interactions"]+=len(recipients)
                            pending.extend((wk,sender,r) for r in recipients)
                            if len(pending)>=BATCH:
                                db.executemany(sql,pending)
                                db.commit()
                                pending.clear()
                    if stats["csv_rows"]%25000==0:
                        print(f"Scanned {stats['csv_rows']:,} rows; {stats['unique_eligible_messages']:,} unique eligible messages.",flush=True)
            if pending:
                db.executemany(sql,pending)
                db.commit()
            seen.clear()
            if not weeks:
                raise ValueError("No eligible messages (date/sender/distinct To-Cc recipient) after parsing/deduplication.")
            st=source.stat()
            if st.st_size!=source_bytes or st.st_mtime_ns!=source_mtime:
                raise RuntimeError("Source CSV changed during reconstruction.")
            start=choose_start(weeks,window_start)
            last=start+7*(WEEKS-1)
            end=start+7*WEEKS
            # Activity is total weighted in+out communication over all edges
            # in the window, then keep the induced directed subnetwork.
            activity: Counter = Counter()
            for field in ("sender","receiver"):
                for node,count in db.execute(f"SELECT {field},SUM(n) FROM edges WHERE wk BETWEEN ? AND ? GROUP BY {field}",(start,last)):
                    activity[node]+=int(count)
            if len(activity)<NODES:
                raise ValueError(f"Only {len(activity)} active address nodes in chosen date window; cannot construct the prescribed {NODES}-node tensor.")
            chosen=sorted(activity,key=lambda h:(-activity[h],h))[:NODES]
            index={h:i+1 for i,h in enumerate(chosen)}
            marks=",".join("?" for _ in chosen)
            count_rows=0
            total_retained=0
            print("Writing aggregated induced-network triplets...",flush=True)
            temporary_triplets=Path(scratch)/"triplets.csv"
            with temporary_triplets.open("w",encoding="ascii",newline="") as f:
                w=csv.writer(f)
                w.writerow(["sender_index","receiver_index","week_index","count"])
                query = f"SELECT wk,sender,receiver,n FROM edges WHERE wk BETWEEN ? AND ? AND sender IN ({marks}) AND receiver IN ({marks}) ORDER BY wk,sender,receiver"
                for wk,sender,receiver,n in db.execute(query,[start,last,*chosen,*chosen]):
                    w.writerow([index[sender],index[receiver],1+(wk-start)//7,n])
                    count_rows+=1
                    total_retained+=n
            if not count_rows:
                raise ValueError("No nonzero retained edges within the selected 200-node induced network.")
            summary={
                "schema":SCHEMA,
                "dataset_name":"enron",
                "is_historical_tensor_replication":False,
                "preprocessing":(
                    "NEW reconstruction from raw file,message CSV, NOT the undocumented archived tensor. "
                    "Parse RFC From/To/Cc/Date/Message-ID; lower-case emails, hash addresses, exclude self edges; "
                    "deduplicate by first eligible lower-cased Message-ID or exact message SHA256 fallback (CRLF normalized). "
                    "196 UTC Monday-start weeks; automatic window maximizes unique eligible message count, ties earliest, "
                    "or explicitly supplied Monday start. Top 200 nodes by total incoming plus outgoing edge count in window, "
                    "ties ascending address SHA256. Count sender-to-each-distinct-To/Cc-recipient in induced top-200 network, "
                    "exclude Bcc; no normalization. Missing/invalid messages skipped with counts."
                ),
                "objective_space":"New 200x200x196 directed weekly count tensor from raw email CSV (not the archived historical tensor)",
                "dims":[NODES,NODES,WEEKS],
                "source_csv_sha256":source_sha,
                "source_csv_bytes":source_bytes,
                "source_csv_name":source.name,
                "window_requested_start":window_start,
                "window_start_utc":date.fromordinal(start).isoformat(),
                "window_end_exclusive_utc":date.fromordinal(end).isoformat(),
                "window_policy":"explicit_monday_utc" if window_start else "max_unique_eligible_message_count_tie_earliest",
                "first_eligible_week_utc":date.fromordinal(min(weeks)).isoformat(),
                "last_eligible_week_utc":date.fromordinal(max(weeks)).isoformat(),
                "unique_eligible_messages_in_window":sum(weeks.get(start+7*i,0) for i in range(WEEKS)),
                "active_addresses_in_window":len(activity),
                "selection_hashes_sha256_in_index_order":[h.hex() for h in chosen],
                "selection_activity_in_index_order":[int(activity[h]) for h in chosen],
                "triplets_nonzero_count":count_rows,
                "retained_directed_interactions":int(total_retained),
                "counts":{k:int(stats.get(k,0)) for k in [
                    "csv_rows","malformed_headers","invalid_or_missing_date","ambiguous_or_missing_sender",
                    "no_nonself_to_cc_recipient","malformed_addresses","naive_date_assumed_utc",
                    "eligible_rows_with_message_id","eligible_rows_without_message_id","duplicate_eligible_rows",
                    "unique_eligible_messages","unique_eligible_directed_interactions"]},
                "text_encoding":"UTF-8 (BOM accepted); replacement characters for malformed bytes",
                "naive_date_policy":"interpret as UTC",
                "recipient_policy":"one count per distinct valid To/Cc address per unique eligible message, excluding sender",
                "address_tie_break":"hex SHA256 ascending",
                "raw_content_saved":False,
            }
            temporary_metadata=Path(scratch)/"metadata.json"
            temporary_metadata.write_text(json.dumps(summary,indent=2,sort_keys=True)+"\n",encoding="utf-8")
            # Publish only after successful end-to-end processing. The
            # caller uses a fresh private scratch directory per execution.
            if triplets.exists() or metadata_path.exists():
                raise FileExistsError("Destination appeared during reconstruction.")
            temporary_triplets.replace(triplets)
            temporary_metadata.replace(metadata_path)
            print(f"Constructed {NODES}x{NODES}x{WEEKS}, {count_rows:,} nonzeros, {total_retained:,} directed interactions.",flush=True)
            return summary
        finally:
            db.close()


def main() -> int:
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--csv",required=True,type=Path)
    p.add_argument("--triplets",required=True,type=Path)
    p.add_argument("--metadata",required=True,type=Path)
    p.add_argument("--window-start",default="",help="Optional ISO Monday (UTC); otherwise deterministic max-message window.")
    args=p.parse_args()
    try:
        rebuild(args.csv,args.triplets,args.metadata,args.window_start)
    except (ValueError, OSError, RuntimeError, sqlite3.Error, csv.Error) as exc:
        # A structural error could otherwise contain raw headers; our
        # raised messages contain only source names, counts, and policies.
        print(f"Enron reconstruction failed: {exc}",file=sys.stderr)
        return 1
    return 0


if __name__=="__main__":
    raise SystemExit(main())
