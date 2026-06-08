from selenium import webdriver
from selenium.webdriver.chrome.service import Service
from selenium.webdriver.chrome.options import Options

import time

# 设置WebDriver路径
driver_path = '/share/work/wanghj/biosoft/chromedriver/chromedriver-linux64/chromedriver'
chrome_path = '/share/work/wanghj/biosoft/chromedriver/chrome-linux64/chrome'

chrome_options = Options()
chrome_options.binary_location = chrome_path

service = Service(driver_path)
driver = webdriver.Chrome(service=service, options=chrome_options)


link_nuohe = 'http://api.data-deliver.novogene.com/task/JumpUrl?UserName=X101SC23112950-Z01-J033&CallbackUrl=CP2023041300095%2FH101SC23112950%2FRSHR00104%2FX101SC23112950-Z01%2FX101SC23112950-Z01-J033%2F&AuthName=email&Sign=00db42ad3f2d67613de57684e7ec0e0c'
driver.get(link_nuohe)

# 找到并点击按钮
button = driver.find_element_by_xpath('//a[contains(text(), "Create Link")]')
button.click()

time.sleep(5)  # 调整等待时间


driver.quit()
