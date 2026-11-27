# Release assets from a local tag

The source archive includes the committed project tree. The evidence archive
contains the recorded Route A build, arithmetic, comparison, degree-budget and
mutation evidence. Original EPYC timing and machine-class fields are retained.
The supplied transcripts use relative labels for machine-specific build paths.
The evidence archive carries the source and restoration hash manifests and does
not require the original search archives.

From the approved checkout, use the approved local tag and a new destination.

```sh
python3 verification/release-assets.py "$tag" "$destination"
(cd "$destination" && sha256sum -c SHA256SUMS)
```

The tag resolves to a commit before either archive is generated. Git provides
the tree, modes and commit timestamp. The gzip wrapper fixes its timestamp and
omits the source filename. Record the Git, Python and zlib versions with the
release build. To verify fixed bytes or check a downloaded asset, run the same
command with the same versions in a second directory and compare both
`SHA256SUMS` files and `SOURCE-COMMIT.txt`. Reuse the verified files on GitHub
and Zenodo.

The source archive can also be compared directly to the tagged Git tree after
decompression. The evidence archive paths are a subset of that tree.

```sh
commit=$(cat "$destination/SOURCE-COMMIT.txt")
prefix="bck-sign-uncertainty-highd-lean4-$tag"
git -c tar.umask=0022 archive --format=tar --prefix="$prefix/" "$commit" |
  cmp - <(gzip -dc "$destination/$prefix-source.tar.gz")
```
