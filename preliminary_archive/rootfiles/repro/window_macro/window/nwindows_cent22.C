#ifdef __CLING__
#pragma cling optimize(0)
#endif
void nwindows_cent22()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:32 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-640.9026,227.8704,3638.448);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t g_nwindows_cent22_fx1103[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_nwindows_cent22_fy1103[8] = { 1528.32, 1451.52, 2634.216, 2250.15, 1820.033, 1389.937, 1021.271, 360.898 };
   Double_t g_nwindows_cent22_fex1103[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_nwindows_cent22_fey1103[8] = { 0, 0, 0.004117111, 0.01467962, 0.02198579, 0.02662214, 0.03047273, 0.01235411 };
   TGraphErrors *gre = new TGraphErrors(8,g_nwindows_cent22_fx1103,g_nwindows_cent22_fy1103,g_nwindows_cent22_fex1103,g_nwindows_cent22_fey1103);
   gre->SetName("g_nwindows_cent22");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_nwindows_cent221103 = new TH1F("Graph_g_nwindows_cent221103","Graph",100,0,185.8);
   Graph_g_nwindows_cent221103->SetMinimum(1);
   Graph_g_nwindows_cent221103->SetMaximum(3424.48);
   Graph_g_nwindows_cent221103->SetDirectory(nullptr);
   Graph_g_nwindows_cent221103->SetStats(0);
   Graph_g_nwindows_cent221103->SetLineWidth(2);
   Graph_g_nwindows_cent221103->SetMarkerStyle(20);
   Graph_g_nwindows_cent221103->SetMarkerSize(1.2);
   Graph_g_nwindows_cent221103->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_nwindows_cent221103->GetXaxis()->SetRange(1,101);
   Graph_g_nwindows_cent221103->GetXaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent221103->GetXaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent221103->GetXaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent221103->GetXaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent221103->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent221103->GetXaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent221103->GetYaxis()->SetTitle("#bar{N}_{windows}");
   Graph_g_nwindows_cent221103->GetYaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent221103->GetYaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent221103->GetYaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent221103->GetYaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent221103->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent221103->GetYaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent221103->GetZaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent221103->GetZaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent221103->GetZaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent221103->GetZaxis()->SetTitleOffset(1);
   Graph_g_nwindows_cent221103->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_nwindows_cent221103);
   
   gre->Draw("apl");
   TLatex *   tex = new TLatex(0.55,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.55,0.8,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.55,0.75,"44-46%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
