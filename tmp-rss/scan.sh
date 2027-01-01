# scan.sh <library> <library>: heap-step.R for both, two processes at once, in alternating order.
echo "lib,case,extra,collect_every,rise,grow,idle_rss,rss_built,rss_called,live_idle,live_before,live_after,max_used,heap_above"
{
  for extra in 0 0 0 0 0 0.25 0.5 1 2 3 4 6 8 12; do for l in $1 $2; do echo "$l io_yft_fn $extra 0 none"; done; done
  for extra in 0 0 0 0 0 0.5 2 8; do for l in $1 $2; do echo "$l io_yft_fn $extra 100000 none"; done; done
  for rise in r native; do for every in 0 0 0 100000 100000 100000; do for l in $1 $2; do
    echo "$l io_yft_fn 0 $every $rise"; done; done; done
  for l in $1 $2; do for every in 0 0 100000; do echo "$l io_yft_gr 0 $every none"; done; done
} | xargs -P2 -L1 sh -c 'Rscript tmp-rss/heap-step.R . $0 $1 $2 $3 $4 2>/dev/null'
