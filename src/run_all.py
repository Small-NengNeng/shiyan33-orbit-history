"""按顺序运行：初筛 → 全球图 → 代表点 Δv。"""
from screen import main as screen_main
from globe_viz import main as globe_main
from deltav_viz import main as deltav_main


if __name__ == "__main__":
    screen_main()
    globe_main()
    deltav_main()
