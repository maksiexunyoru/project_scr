
#加载rsvg包
library(rsvg)

svgfile = '/home/wanghj/person/zx-20200701-123_deg/ann/Gln-7S1_Gln-7S2_Gln-7S4_vs_FM1_FM2_FM3/Anno_enrichment/pathway/kegg_enrichment/Gln-7S1_Gln-7S2_Gln-7S4_vs_FM1_FM2_FM3.KEGG.svg'
outdile = "/home/wanghj/person/zx-20200701-123_deg/ann/Gln-7S1_Gln-7S2_Gln-7S4_vs_FM1_FM2_FM3/Anno_enrichment/pathway/kegg_enrichment/my/seqlog.png"
#将svg转换成pdf
# rsvg_pdf(svgfile, file = "seqlog.pdf", width = 12, height = 7)
#将svg转换成png
rsvg_png(svgfile, 
         file = outdile , 
         width = 1440, 
         height = 1080)



library(magick)

# 读取PNG图像
image <- image_read(outdile)

# 设置背景色为白色
image <- image_background(image, "white") %>% image_flatten()

# 保存修改后的图像
image_write(image, outdile)
