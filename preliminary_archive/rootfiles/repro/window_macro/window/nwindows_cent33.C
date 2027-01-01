#ifdef __CLING__
#pragma cling optimize(0)
#endif
void nwindows_cent33()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:33 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-640.9079,227.8704,3638.478);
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
   
   Double_t g_nwindows_cent33_fx1114[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_nwindows_cent33_fy1114[8] = { 1528.32, 1451.52, 2634.237, 2250.228, 1820.143, 1390.059, 1021.412, 360.9482 };
   Double_t g_nwindows_cent33_fex1114[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_nwindows_cent33_fey1114[8] = { 0, 0, 0.00138841, 0.005053725, 0.00788451, 0.01038992, 0.01313485, 0.005931303 };
   TGraphErrors *gre = new TGraphErrors(8,g_nwindows_cent33_fx1114,g_nwindows_cent33_fy1114,g_nwindows_cent33_fex1114,g_nwindows_cent33_fey1114);
   gre->SetName("g_nwindows_cent33");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_nwindows_cent331114 = new TH1F("Graph_g_nwindows_cent331114","Graph",100,0,185.8);
   Graph_g_nwindows_cent331114->SetMinimum(1);
   Graph_g_nwindows_cent331114->SetMaximum(3424.508);
   Graph_g_nwindows_cent331114->SetDirectory(nullptr);
   Graph_g_nwindows_cent331114->SetStats(0);
   Graph_g_nwindows_cent331114->SetLineWidth(2);
   Graph_g_nwindows_cent331114->SetMarkerStyle(20);
   Graph_g_nwindows_cent331114->SetMarkerSize(1.2);
   Graph_g_nwindows_cent331114->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_nwindows_cent331114->GetXaxis()->SetRange(1,101);
   Graph_g_nwindows_cent331114->GetXaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent331114->GetXaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent331114->GetXaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent331114->GetXaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent331114->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent331114->GetXaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent331114->GetYaxis()->SetTitle("#bar{N}_{windows}");
   Graph_g_nwindows_cent331114->GetYaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent331114->GetYaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent331114->GetYaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent331114->GetYaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent331114->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent331114->GetYaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent331114->GetZaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent331114->GetZaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent331114->GetZaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent331114->GetZaxis()->SetTitleOffset(1);
   Graph_g_nwindows_cent331114->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_nwindows_cent331114);
   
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
      tex = new TLatex(0.55,0.75,"66-68%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
